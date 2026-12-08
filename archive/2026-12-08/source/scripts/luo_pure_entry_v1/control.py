"""Single-executor SSH controller reusing project-sanctioned transport.py."""
from pathlib import Path
import sys
import json
import hashlib
import gzip
import base64
import tarfile
import io

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_PURE_ENTRY_v1/run01"
sys.path.insert(0, str(ROOT / "scripts/luo_author_code_v1"))
import transport

transport.RUN = R

def req(tag, code, timeout=120):
    raw = transport.request(tag, code, timeout)
    z = json.loads(raw)
    (R / (tag + ".json")).write_text(json.dumps(z, ensure_ascii=False, indent=2), encoding="utf-8")
    return z

HEAD = """from pathlib import Path
import os, json, hashlib, subprocess, gzip, base64
a = Path('/home/data/t130627/coronary_Tcell/atlas')
d = a / 'results/LUO_PURE_ENTRY_v1/run01'
"""

if sys.argv[1] == "stage":
    staged_names = [
        "config.json",
        "selected_features.csv",
        "LUO_CD8AB_members.csv",
        "LUO_CD8A_members.csv",
        "reference_10gene_counts.csv.gz",
        "h30_pipeline_source.R",
    ]
    files = {n: R / n for n in staged_names}
    files.update({n: Path(__file__).with_name(n) for n in ["pipeline.R", "worker.py"]})
    payload = {n: base64.b64encode(gzip.compress(q.read_bytes())).decode() for n, q in files.items()}
    code = HEAD + f"payload={payload!r}\n" + """
assert not d.exists(), 'Existing run directory on server; no duplicate launch'
avail = int(next(v for v in Path('/proc/meminfo').read_text().splitlines() if v.startswith('MemAvailable:')).split()[1])
ncpu = len(os.sched_getaffinity(0))
load = os.getloadavg()
assert avail > 100 * 1024**2 and ncpu >= 8, f'Insufficient resources: avail_kB={avail}, ncpu={ncpu}, load={load}'
d.mkdir(parents=True)
for n, v in payload.items():
    (d / n).write_bytes(gzip.decompress(base64.b64decode(v)))
py = json.loads((a / 'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
j = subprocess.Popen(
    ['python3', 'worker.py'],
    cwd=d,
    env=dict(os.environ, RETICULATE_PYTHON=py),
    stdout=open(d / 'worker.log', 'x'),
    stderr=subprocess.STDOUT,
    stdin=subprocess.DEVNULL,
    start_new_session=True,
)
print(json.dumps(dict(pid=j.pid, available_kB=avail, ncpu=ncpu, load=load, phase='synthetic preflight -> single-read extract -> parallel LUO_CD8AB & LUO_CD8A fits')))
"""
    print(json.dumps(req("01_stage", code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "status":
    code = HEAD + """
names = [
    'preflight.json', 'preflight_exit.json',
    'extract_done.json', 'extract_exit.json',
    'LUO_CD8AB_done.json', 'LUO_CD8AB_exit.json',
    'LUO_CD8A_done.json', 'LUO_CD8A_exit.json',
    'complete.json'
]
o = {n: (d / n).read_text() for n in names if (d / n).exists()}
for n in ['preflight.log', 'extract.log', 'LUO_CD8AB.log', 'LUO_CD8A.log', 'worker.log']:
    if (d / n).exists():
        lines = [l for l in (d / n).read_text(errors='replace').splitlines() if not l.startswith(('0%', '****', '[----', 'Epochs completed'))]
        o[n] = '\\n'.join(lines)[-1800:]
print(json.dumps(o))
"""
    print(json.dumps(req("status_" + sys.argv[2], code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "resume_fix":
    # Preserve attempt-1 failure logs (missing R.utils for fread on .gz; fixed via base R gzfile + read.csv)
    p_bytes = Path(__file__).with_name("pipeline.R").read_bytes()
    payload = base64.b64encode(gzip.compress(p_bytes)).decode()
    code = HEAD + f"payload={payload!r}\n" + """
import shutil
assert d.exists() and (d / 'extract_exit.json').exists() and not (d / 'complete.json').exists()
assert json.loads((d / 'extract_exit.json').read_text())['exit_code'] != 0
arch = d / 'attempt1_fread_gz_failure'
arch.mkdir(exist_ok=False)
for f in list(d.iterdir()):
    if f.is_file() and (f.name.startswith(('preflight', 'extract', 'synthetic')) or f.name == 'worker.log'):
        shutil.move(str(f), str(arch / f.name))
(d / 'pipeline.R').write_bytes(gzip.decompress(base64.b64decode(payload)))
py = json.loads((a / 'results/LUO_UMAP_SEPARATION_v1/run01/config.json').read_text())['python']
j = subprocess.Popen(
    ['python3', 'worker.py'],
    cwd=d,
    env=dict(os.environ, RETICULATE_PYTHON=py),
    stdout=open(d / 'worker.log', 'x'),
    stderr=subprocess.STDOUT,
    stdin=subprocess.DEVNULL,
    start_new_session=True,
)
print(json.dumps(dict(pid=j.pid, archived_failure_files=[x.name for x in sorted(arch.iterdir())], fix='base_R_gzfile_read_csv_tested_in_preflight')))
"""
    print(json.dumps(req("02_resume_fix", code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "collect":
    code = HEAD + """
import tarfile, io
assert (d / 'complete.json').exists(), 'Not complete yet'
buf = io.BytesIO()
manifest = []
with tarfile.open(fileobj=buf, mode='w:gz') as t:
    for f in sorted(d.iterdir()):
        if f.is_dir() and f.name == 'attempt1_fread_gz_failure':
            for sf in sorted(f.iterdir()):
                if sf.is_file() and not sf.name.startswith('synthetic'):
                    data = sf.read_bytes()
                    rel = f'{f.name}/{sf.name}'
                    manifest.append(dict(name=rel, bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
                    t.add(sf, arcname=rel, recursive=False)
            continue
        if not f.is_file() or f.suffix == '.rds' or f.name.startswith('synthetic') or f.name.endswith('_members.csv'):
            continue
        data = f.read_bytes()
        manifest.append(dict(name=f.name, bytes=len(data), sha256=hashlib.sha256(data).hexdigest()))
        t.add(f, arcname=f.name, recursive=False)
data = buf.getvalue()
print(json.dumps(dict(manifest=manifest, sha256=hashlib.sha256(data).hexdigest(), data=base64.b64encode(data).decode())))
"""
    z = req("collect_final", code, 240)
    data = base64.b64decode(z.pop("data"))
    assert hashlib.sha256(data).hexdigest() == z["sha256"]
    dest = R / "remote"
    dest.mkdir(exist_ok=False)
    with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as t:
        t.extractall(dest, filter="data")
    assert all(hashlib.sha256((dest / v["name"]).read_bytes()).hexdigest() == v["sha256"] for v in z["manifest"])
    (R / "remote_manifest.json").write_text(json.dumps(z, indent=2))
    print("Collected and SHA verified", len(z["manifest"]), "files")
