"""Stage, monitor and collect LUO_UMAP_SEPARATION_v1 on staru06-server within strict SSH rules."""
from pathlib import Path
import sys, json, base64, hashlib, tarfile, io

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_UMAP_SEPARATION_v1/run01'
sys.path.insert(0, str(ROOT / 'scripts/luo_author_code_v1'))
import transport
transport.RUN = RUN

REMOTE = '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UMAP_SEPARATION_v1/run01'


def request_raw(label, code, timeout=120):
    try:
        return transport.request(label, code, timeout)
    except RuntimeError:
        d = RUN / 'logs' / label
        rc = json.loads((d / '1_receipt.json').read_text())
        err = (d / '1_stderr.log').read_text(errors='replace')
        b = (d / '1_stdout.log').read_bytes()
        assert rc['exit_code'] in (3221225477, 3221226356) and 'debug1: Exit status 0' in err
        json.loads(b)
        (d / 'client_cleanup_reconciled.json').write_text(json.dumps(dict(
            local_exit=rc['exit_code'], remote_exit=0, complete_JSON=True, replayed=False
        ), indent=2))
        return b


def request_json(label, code, timeout=120):
    return json.loads(request_raw(label, code, timeout))


def stage(phase: str, label: str = None):
    if label is None:
        label = f'launch_{phase}'
    local_files = {
        'config.json': RUN / 'config.json',
        'inputs/cells.csv': RUN / 'inputs/cells.csv',
        'inputs/patients.csv': RUN / 'inputs/patients.csv',
        'pipeline.R': Path(__file__).parent / 'pipeline.R',
        'analyze.py': Path(__file__).parent / 'analyze.py',
    }
    payload = {
        rel: dict(
            data=base64.b64encode(p.read_bytes()).decode(),
            sha256=hashlib.sha256(p.read_bytes()).hexdigest()
        )
        for rel, p in local_files.items()
    }
    code = 'root=' + repr(REMOTE) + '\nphase=' + repr(phase) + '\npayload=' + repr(payload) + '\n' + r'''
import os, json, subprocess, base64, hashlib
from pathlib import Path

r = Path(root)
r.mkdir(parents=True, exist_ok=True)
(r / 'inputs').mkdir(exist_ok=True)
assert not (r / f'{phase}_launch.json').exists(), f'Duplicate launch blocked for {phase}'

if phase == 'compute':
    pre = json.loads((r / 'preflight.json').read_text())
    pexit = json.loads((r / 'preflight_exit.json').read_text())
    assert pre['status'] == 'PREFLIGHT_PASS' and pexit['exit'] == 0, 'Preflight must pass before compute'

for rel, item in payload.items():
    raw = base64.b64decode(item['data'])
    assert hashlib.sha256(raw).hexdigest() == item['sha256'], f'SHA mismatch staging {rel}'
    dst = r / rel
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        assert dst.read_bytes() == raw, f'Staged file drift detected on {rel}'
    else:
        dst.write_bytes(raw)

sup_code = """import os, resource, subprocess, json, time
from pathlib import Path
r = Path(__file__).parent
resource.setrlimit(resource.RLIMIT_AS, (48 * 1024**3, 48 * 1024**3))
os.sched_setaffinity(0, sorted(os.sched_getaffinity(0))[:4])
phase = PHASE_STR
py = '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python'
e = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1', RETICULATE_PYTHON=py)
with (r / (phase + '_stdout.log')).open('x') as o, (r / (phase + '_stderr.log')).open('x') as er:
    p = subprocess.Popen([py, str(r / 'analyze.py'), 'preflight' if phase.startswith('preflight') else 'compute', str(r)],
                         cwd=r, env=e, stdout=o, stderr=er)
    (r / (phase + '_pid.json')).write_text(json.dumps(dict(pid=p.pid, start=time.time())))
    rc = p.wait()
(r / (phase + '_exit.json')).write_text(json.dumps(dict(exit=rc, end=time.time())))
""".replace('PHASE_STR', repr(phase))

sp = r / f'{phase}_supervisor.py'
sp.write_text(sup_code)
with (r / f'{phase}_sup_out.log').open('x') as o, (r / f'{phase}_sup_err.log').open('x') as er:
    p = subprocess.Popen(['python3', str(sp)], cwd=r, stdout=o, stderr=er, start_new_session=True)

info = dict(supervisor_pid=p.pid, phase=phase, staged_hashes={k: v['sha256'] for k, v in payload.items()})
(r / f'{phase}_launch.json').write_text(json.dumps(info, indent=2))
print(json.dumps(info))
'''
    res = request_json(label, code, timeout=120)
    (RUN / f'{label}.json').write_text(json.dumps(res, indent=2), encoding='utf-8')
    print(json.dumps(res, indent=2))


def status(phase: str, label: str):
    code = 'root=' + repr(REMOTE) + '\nphase=' + repr(phase) + '\n' + r'''
from pathlib import Path
import json, os

r = Path(root)
out = {}
for name in [f'{phase}_pid.json', f'{phase}_exit.json', 'R_preflight.json', 'preflight.json',
             'r_upstream_complete.json', 'selection_decision.json', 'analysis_complete.json']:
    p = r / name
    if p.exists():
        out[name] = json.loads(p.read_text())
if f'{phase}_pid.json' in out:
    pid = out[f'{phase}_pid.json']['pid']
    try:
        os.kill(pid, 0)
        out['process_alive'] = True
    except OSError:
        out['process_alive'] = False
if (r / 'qc_rule_summary.csv').exists():
    out['qc_rule_summary'] = (r / 'qc_rule_summary.csv').read_text()
for name in [f'{phase}_stdout.log', f'{phase}_stderr.log', f'{phase}_sup_err.log']:
    p = r / name
    if p.exists():
        out[name] = p.read_text(errors='replace')[-4500:]
print(json.dumps(out))
'''
    res = request_json(label, code, timeout=90)
    (RUN / f'{label}.json').write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(res, indent=2, ensure_ascii=False))


def collect(label: str = 'collect01'):
    code = 'root=' + repr(REMOTE) + '\n' + r'''
from pathlib import Path
import json, hashlib, base64, tarfile, io

r = Path(root)
assert json.loads((r / 'compute_exit.json').read_text())['exit'] == 0
assert json.loads((r / 'analysis_complete.json').read_text())['status'] == 'ANALYSIS_COMPLETE'
files = [
    p for p in r.rglob('*')
    if p.is_file()
    and (p.suffix in ('.csv', '.gz', '.json', '.log', '.txt'))
    and not p.name.startswith(('synthetic', 'SYN'))
    and 'inputs/' not in str(p.relative_to(r)).replace('\\', '/')
]
buf = io.BytesIO()
manifest = []
with tarfile.open(fileobj=buf, mode='w:gz') as tar:
    for p in sorted(files):
        rel = str(p.relative_to(r)).replace('\\', '/')
        tar.add(p, arcname=rel)
        manifest.append(dict(name=rel, bytes=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
raw_tar = buf.getvalue()
print(json.dumps(dict(manifest=manifest, tar_bytes=len(raw_tar), sha256=hashlib.sha256(raw_tar).hexdigest(),
                      data=base64.b64encode(raw_tar).decode())))
'''
    z = request_json(label, code, timeout=240)
    raw_tar = base64.b64decode(z.pop('data'))
    assert hashlib.sha256(raw_tar).hexdigest() == z['sha256']
    (RUN / 'collected_exports.tar.gz').write_bytes(raw_tar)
    with tarfile.open(fileobj=io.BytesIO(raw_tar), mode='r:gz') as tar:
        tar.extractall(RUN / 'remote', filter='data')
    for item in z['manifest']:
        p = RUN / 'remote' / item['name']
        assert hashlib.sha256(p.read_bytes()).hexdigest() == item['sha256'], f"Hash mismatch {item['name']}"
    (RUN / 'collection_receipt.json').write_text(json.dumps(z, indent=2), encoding='utf-8')
    print('COLLECTED', len(z['manifest']), 'files,', len(raw_tar), 'compressed bytes')


if __name__ == '__main__':
    cmd = sys.argv[1]
    globals()[cmd](*sys.argv[2:])
