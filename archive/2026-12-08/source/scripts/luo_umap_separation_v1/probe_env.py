"""Read-only server environment, process, asset and package inventory probe (zero RDS reads)."""
from pathlib import Path
import sys, json

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/LUO_UMAP_SEPARATION_v1/run01'
for p in ['logs', 'administrative_before', 'remote', 'inputs']:
    (RUN / p).mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(ROOT / 'scripts/luo_author_code_v1'))
import transport
transport.RUN = RUN

REMOTE = '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UMAP_SEPARATION_v1/run01'

def request_json(label, code, timeout=90):
    try:
        b = transport.request(label, code, timeout)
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
    return json.loads(b)

code = 'remote_run=' + repr(REMOTE) + '\n' + r'''
import os, socket, json, subprocess
from pathlib import Path

assert socket.gethostname() == 'staru06-server', f"Unexpected host: {socket.gethostname()}"
assert os.getuid() == 1280, f"Unexpected uid: {os.getuid()}"
r = Path(remote_run)
existing_remote = r.exists()

assets = {
    'luo_upstream_rds': '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/luo_upstream_v1.rds',
    'adt_cache_rds': '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds',
    'tcell_annotated_rds': '/home/data/t130627/coronary_Tcell/atlas/objects/atlas_Tcells_annotated.rds',
    'tcell_reviewed_csv': '/home/data/t130627/coronary_Tcell/atlas/results/tables/atlas_T_reviewed_v1_cell_labels.csv',
    'task_library': '/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library',
    'shared_r_libs': '/home/data/t130627/R_libs',
}
asset_info = {}
for k, p in assets.items():
    pp = Path(p)
    asset_info[k] = dict(exists=pp.exists(), is_file=pp.is_file(), bytes=pp.stat().st_size if pp.exists() and pp.is_file() else None)

py = '/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_PAGA_DPT_01_v1/private_env/bin/python'
e = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1', NUMBA_NUM_THREADS='1')
py_code = """
import json, sys, importlib.metadata as md
pkgs = ['umap-learn', 'numpy', 'pandas', 'scipy', 'scikit-learn', 'numba', 'scrublet', 'leidenalg', 'igraph']
vers = {}
for p in pkgs:
    try: vers[p] = md.version(p)
    except Exception: vers[p] = None
print(json.dumps({'python': sys.version, 'versions': vers}))
"""
p_py = subprocess.run([py, '-c', py_code], env=e, capture_output=True, text=True, timeout=45)

r_code = """
.libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/task_library', '/home/data/t130627/R_libs', .libPaths()))
pkgs <- c('Seurat', 'SeuratObject', 'harmony', 'Matrix', 'data.table', 'jsonlite', 'digest', 'reticulate', 'uwot', 'mclust', 'scDblFinder', 'DoubletFinder', 'SingleCellExperiment', 'UCell', 'igraph')
vers <- setNames(lapply(pkgs, function(p) if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else NULL), pkgs)
cat(jsonlite::toJSON(list(R=R.version.string, libPaths=.libPaths(), versions=vers), auto_unbox=TRUE))
"""
p_r = subprocess.run(['/usr/local/bin/Rscript', '--vanilla', '-e', r_code], env=e, capture_output=True, text=True, timeout=45)

z = dict(
    host=socket.gethostname(),
    uid=os.getuid(),
    existing_remote_run=existing_remote,
    load=os.getloadavg(),
    available_cpus=len(os.sched_getaffinity(0)),
    memory=[x for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith(('MemTotal:', 'MemAvailable:'))],
    own_processes=subprocess.check_output(['ps', '-u', str(os.getuid()), '-o', 'pid=,comm=,etime=,rss='], text=True),
    assets=asset_info,
    python_exit=p_py.returncode,
    python_info=json.loads(p_py.stdout) if p_py.returncode == 0 else p_py.stderr,
    r_exit=p_r.returncode,
    r_info=json.loads(p_r.stdout) if p_r.returncode == 0 else p_r.stderr,
)
print(json.dumps(z))
'''

if __name__ == '__main__':
    res = request_json('probe01', code, timeout=90)
    (RUN / 'resource_probe.json').write_text(json.dumps(res, indent=2, ensure_ascii=False), encoding='utf-8')
    print(json.dumps(res, indent=2, ensure_ascii=False))
