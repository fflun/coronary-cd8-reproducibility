"""Single-executor SSH controller for LUO_DOWNSTREAM_COMPLETION_v1/run01 reusing sanctioned transport.py."""
from pathlib import Path
import sys
import json
import hashlib
import gzip
import base64
import tarfile
import io

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_DOWNSTREAM_COMPLETION_v1/run01"
sys.path.insert(0, str(ROOT / "scripts/luo_author_code_v1"))
import transport

transport.RUN = R

def req(tag, code, timeout=180):
    raw = transport.request(tag, code, timeout)
    z = json.loads(raw)
    (R / f"{tag}.json").write_text(json.dumps(z, ensure_ascii=False, indent=2), encoding="utf-8")
    return z

HEAD = """from pathlib import Path
import os, json, hashlib, subprocess, gzip, base64
a = Path('/home/data/t130627/coronary_Tcell/atlas')
d = a / 'results/LUO_DOWNSTREAM_COMPLETION_v1/run01'
"""

if sys.argv[1] == "stage":
    staged_files = {
        "config.json": R / "config.json",
        "cells_16657.csv.gz": R / "cells_16657.csv.gz",
        "clinical_26.csv": R / "clinical_26.csv",
        "resources/pathway_hsa_links.tsv": R / "resources/pathway_hsa_links.tsv",
        "resources/pathway_hsa_names.tsv": R / "resources/pathway_hsa_names.tsv",
        "resources/pathway_release.txt": R / "resources/pathway_release.txt",
        "r_module_adt_de_pathway.R": Path(__file__).with_name("r_module_adt_de_pathway.R"),
        "py_module_paga_dpt.py": Path(__file__).with_name("py_module_paga_dpt.py"),
        "worker.py": Path(__file__).with_name("worker.py"),
    }
    payload = {n: base64.b64encode(gzip.compress(q.read_bytes())).decode() for n, q in staged_files.items()}
    code = HEAD + f"payload={payload!r}\n" + """
assert not d.exists(), 'Existing run directory on server; no duplicate launch'
avail = int(next(v for v in Path('/proc/meminfo').read_text().splitlines() if v.startswith('MemAvailable:')).split()[1])
ncpu = len(os.sched_getaffinity(0))
load = os.getloadavg()
assert avail > 80 * 1024**2 and ncpu >= 8, f'Insufficient resources: avail_kB={avail}, ncpu={ncpu}, load={load}'
(d / 'resources').mkdir(parents=True)
for n, v in payload.items():
    target = d / n
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_bytes(gzip.decompress(base64.b64decode(v)))
j = subprocess.Popen(
    ['python3', 'worker.py'],
    cwd=d,
    stdout=open(d / 'worker.log', 'x'),
    stderr=subprocess.STDOUT,
    stdin=subprocess.DEVNULL,
    start_new_session=True,
)
print(json.dumps(dict(pid=j.pid, available_kB=avail, ncpu=ncpu, load=load, phase='r_preflight + py_preflight -> r_compute -> py_compute')))
"""
    print(json.dumps(req("01_stage", code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "status":
    code = HEAD + """
names = [
    'r_preflight.json', 'r_preflight_exit.json',
    'py_preflight.json', 'py_preflight_exit.json',
    'r_compute_done.json', 'r_compute_exit.json',
    'py_compute_done.json', 'py_compute_exit.json',
    'complete.json'
]
o = {n: (d / n).read_text() for n in names if (d / n).exists()}
for n in ['r_preflight.log', 'py_preflight.log', 'r_compute.log', 'py_compute.log', 'worker.log']:
    if (d / n).exists():
        lines = (d / n).read_text(errors='replace').splitlines()
        o[n] = '\\n'.join(lines)[-2200:]
o['files_present'] = sorted(f.name for f in d.iterdir() if f.is_file())
o['ps'] = subprocess.check_output(['ps', '-u', os.environ.get('USER', 't130627'), '-o', 'pid,pcpu,rss,etime,comm'], text=True)
print(json.dumps(o))
"""
    print(json.dumps(req("status_" + sys.argv[2], code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "resume_py_preflight":
    py_b = base64.b64encode(gzip.compress(Path(__file__).with_name("py_module_paga_dpt.py").read_bytes())).decode()
    wk_b = base64.b64encode(gzip.compress(Path(__file__).with_name("worker.py").read_bytes())).decode()
    code = HEAD + f"py_b={py_b!r}\nwk_b={wk_b!r}\n" + """
import shutil
assert d.exists() and (d / 'r_preflight.json').exists() and (d / 'py_preflight_exit.json').exists()
assert not (d / 'r_compute_done.json').exists() and not (d / 'complete.json').exists()
arch = d / 'attempt1_py_preflight_version_attr'
arch.mkdir(exist_ok=False)
for fn in ['py_preflight.log', 'py_preflight_exit.json', 'worker.log']:
    if (d / fn).exists():
        shutil.move(str(d / fn), str(arch / fn))
(d / 'py_module_paga_dpt.py').write_bytes(gzip.decompress(base64.b64decode(py_b)))
(d / 'worker.py').write_bytes(gzip.decompress(base64.b64decode(wk_b)))
j = subprocess.Popen(
    ['python3', 'worker.py'],
    cwd=d,
    stdout=open(d / 'worker.log', 'x'),
    stderr=subprocess.STDOUT,
    stdin=subprocess.DEVNULL,
    start_new_session=True,
)
print(json.dumps(dict(pid=j.pid, archived=[x.name for x in sorted(arch.iterdir())], reused_r_preflight=True, fix='importlib_metadata_version_for_scipy_scanpy_anndata')))
"""
    print(json.dumps(req("02_resume_py_preflight", code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "resume_a3":
    r_b = base64.b64encode(gzip.compress(Path(__file__).with_name("r_module_adt_de_pathway.R").read_bytes())).decode()
    wk_b = base64.b64encode(gzip.compress(Path(__file__).with_name("worker.py").read_bytes())).decode()
    code = HEAD + f"r_b={r_b!r}\nwk_b={wk_b!r}\n" + """
import shutil
assert d.exists() and (d / 'r_compute_exit.json').exists() and not (d / 'complete.json').exists()
arch = d / 'attempt2_r_compute_bool_parse'
arch.mkdir(exist_ok=False)
for fn in ['r_compute.log', 'r_compute_exit.json', 'worker.log']:
    if (d / fn).exists():
        shutil.move(str(d / fn), str(arch / fn))
(d / 'r_module_adt_de_pathway.R').write_bytes(gzip.decompress(base64.b64decode(r_b)))
(d / 'worker.py').write_bytes(gzip.decompress(base64.b64decode(wk_b)))
j = subprocess.Popen(
    ['python3', 'worker.py'],
    cwd=d,
    stdout=open(d / 'worker.log', 'x'),
    stderr=subprocess.STDOUT,
    stdin=subprocess.DEVNULL,
    start_new_session=True,
)
print(json.dumps(dict(pid=j.pid, archived=[x.name for x in sorted(arch.iterdir())], fix='as_bool_for_python_True_False_strings_resuming_from_Part_A3')))
"""
    print(json.dumps(req("03_resume_a3", code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "collect":
    code = HEAD + """
import tarfile, io
assert (d / 'complete.json').exists(), 'Not complete yet'
skip = {'KEGG_cache.rds', 'cells_16657.csv.gz'}
buf = io.BytesIO()
manifest = []
with tarfile.open(fileobj=buf, mode='w:gz') as t:
    for f in sorted(d.iterdir()):
        if f.is_dir() and f.name.startswith('attempt'):
            for sf in sorted(f.iterdir()):
                if sf.is_file():
                    rel = f.name + '/' + sf.name
                    b = sf.read_bytes()
                    manifest.append({'name': rel, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()})
                    info = tarfile.TarInfo(name=rel)
                    info.size = len(b)
                    t.addfile(info, io.BytesIO(b))
        elif f.is_file() and f.name not in skip:
            b = f.read_bytes()
            manifest.append({'name': f.name, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()})
            info = tarfile.TarInfo(name=f.name)
            info.size = len(b)
            t.addfile(info, io.BytesIO(b))
print(json.dumps({'manifest': manifest, 'tar_b64': base64.b64encode(buf.getvalue()).decode()}))
"""
    res = req("99_collect", code, timeout=300)
    rem_dir = R / "remote"
    rem_dir.mkdir(exist_ok=True)
    raw_tar = base64.b64decode(res["tar_b64"])
    with tarfile.open(fileobj=io.BytesIO(raw_tar), mode="r:gz") as t:
        for member in t.getmembers():
            assert ".." not in member.name and not member.name.startswith("/")
            target = rem_dir / member.name
            target.parent.mkdir(parents=True, exist_ok=True)
            data = t.extractfile(member).read()
            target.write_bytes(data)
    verified = 0
    for item in res["manifest"]:
        lp = rem_dir / item["name"]
        assert lp.exists() and lp.stat().st_size == item["bytes"]
        assert hashlib.sha256(lp.read_bytes()).hexdigest() == item["sha256"], f"SHA mismatch: {item['name']}"
        verified += 1
    receipt = {"status": "COLLECT_VERIFIED", "files_verified": verified, "manifest": res["manifest"]}
    (R / "collect_receipt.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding="utf-8")
    # Overwrite 99_collect.json without huge tar_b64 blob to keep disk tidy
    (R / "99_collect.json").write_text(json.dumps({"manifest": res["manifest"], "files_verified": verified}, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"status": "COLLECT_VERIFIED", "files_verified": verified}, indent=2))
