"""Single-executor SSH controller for LUO_DISCOVERY_REFINEMENT_v1/run01 reusing sanctioned transport.py."""
from pathlib import Path
import sys
import json
import hashlib
import gzip
import base64
import tarfile
import io

ROOT = Path(__file__).resolve().parents[2]
R = ROOT / "results/LUO_DISCOVERY_REFINEMENT_v1/run01"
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
d = a / 'results/LUO_DISCOVERY_REFINEMENT_v1/run01'
"""

if sys.argv[1] == "stage":
    staged_files = {
        "config.json": R / "config.json",
        "cells_g314_16657.csv.gz": R / "cells_g314_16657.csv.gz",
        "clinical_g314_26_rich.csv": R / "clinical_g314_26_rich.csv",
        "coronary4_3029_cells.csv.gz": R / "coronary4_3029_cells.csv.gz",
        "coronary4_sample_manifest.csv": R / "coronary4_sample_manifest.csv",
        "h30_pipeline_source.R": R / "h30_pipeline_source.R",
        "resources/pathway_hsa_links.tsv": R / "resources/pathway_hsa_links.tsv",
        "resources/pathway_hsa_names.tsv": R / "resources/pathway_hsa_names.tsv",
        "resources/pathway_release.txt": R / "resources/pathway_release.txt",
        "r_server_m1_m2.R": Path(__file__).with_name("r_server_m1_m2.R"),
        "py_server_lodo_and_paga6.py": Path(__file__).with_name("py_server_lodo_and_paga6.py"),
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
        o[n] = '\\n'.join(lines)[-2500:]
o['files_present'] = sorted(f.name for f in d.iterdir() if f.is_file())
o['ps'] = subprocess.check_output(['ps', '-u', os.environ.get('USER', 't130627'), '-o', 'pid,pcpu,rss,etime,comm'], text=True)
print(json.dumps(o))
"""
    print(json.dumps(req("status_" + sys.argv[2], code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "resume_r_preflight":
    r_b = base64.b64encode(gzip.compress(Path(__file__).with_name("r_server_m1_m2.R").read_bytes())).decode()
    code = HEAD + f"r_b={r_b!r}\n" + """
import shutil
assert d.exists() and (d / 'py_preflight.json').exists() and (d / 'r_preflight_exit.json').exists()
assert not (d / 'r_compute_done.json').exists() and not (d / 'complete.json').exists()
arch = d / 'attempt1_r_preflight_joinlayers_ns'
arch.mkdir(exist_ok=False)
for fn in ['r_preflight.log', 'r_preflight_exit.json', 'worker.log']:
    if (d / fn).exists():
        shutil.move(str(d / fn), str(arch / fn))
(d / 'r_server_m1_m2.R').write_bytes(gzip.decompress(base64.b64decode(r_b)))
j = subprocess.Popen(
    ['python3', 'worker.py'],
    cwd=d,
    stdout=open(d / 'worker.log', 'x'),
    stderr=subprocess.STDOUT,
    stdin=subprocess.DEVNULL,
    start_new_session=True,
)
print(json.dumps(dict(pid=j.pid, archived=[x.name for x in sorted(arch.iterdir())], reused_py_preflight=True, fix='SeuratObject_JoinLayers_namespace')))
"""
    print(json.dumps(req("02_resume_r_preflight", code), ensure_ascii=False, indent=2))

elif sys.argv[1] == "collect":
    code = HEAD + """
import tarfile, io
assert (d / 'complete.json').exists(), 'Not complete yet'
skip = {
    'KEGG_tables_cache.rds', 'CORONARY4_PURE_CD8AB_3029.rds',
    'cells_g314_16657.csv.gz', 'coronary4_3029_cells.csv.gz', 'm1_cells_for_py.csv.gz'
}
buf = io.BytesIO()
manifest = []
rds_manifest = []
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
        elif f.is_file():
            if f.suffix == '.rds':
                rds_manifest.append({'name': f.name, 'bytes': f.stat().st_size, 'sha256': hashlib.sha256(f.read_bytes()).hexdigest()})
            if f.name not in skip:
                b = f.read_bytes()
                manifest.append({'name': f.name, 'bytes': len(b), 'sha256': hashlib.sha256(b).hexdigest()})
                info = tarfile.TarInfo(name=f.name)
                info.size = len(b)
                t.addfile(info, io.BytesIO(b))
print(json.dumps({'manifest': manifest, 'rds_on_server': rds_manifest, 'tar_b64': base64.b64encode(buf.getvalue()).decode()}))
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
    receipt = {
        "status": "COLLECT_VERIFIED",
        "files_verified": verified,
        "rds_on_server": res["rds_on_server"],
        "manifest": res["manifest"]
    }
    (R / "collect_receipt.json").write_text(json.dumps(receipt, ensure_ascii=False, indent=2), encoding="utf-8")
    (R / "99_collect.json").write_text(json.dumps({
        "manifest": res["manifest"],
        "rds_on_server": res["rds_on_server"],
        "files_verified": verified
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print(json.dumps({"status": "COLLECT_VERIFIED", "files_verified": verified, "rds_on_server": res["rds_on_server"]}, indent=2))
