"""Run synthetic validation, bounded downloads, then the authorized analysis."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import datetime
import gzip
import hashlib
import json
import os
import resource
import shutil
import subprocess
import time
import urllib.request
import urllib.error

RUN = Path.cwd()
CONFIG = json.loads((RUN/'config.json').read_text())
cores = sorted(os.sched_getaffinity(0))[CONFIG['core_offset']:CONFIG['core_offset']+4]
os.sched_setaffinity(0, cores)
resource.setrlimit(resource.RLIMIT_AS, (24*1024**3,24*1024**3))
os.environ.update(OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',OMP_NUM_THREADS='4',NUMBA_NUM_THREADS='1')

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def run_r(phase):
    start = time.monotonic()
    with (RUN/(phase+'.log')).open('x') as log:
        result = subprocess.run(['/usr/local/bin/Rscript','pipeline.R',phase,str(RUN)],stdout=log,stderr=subprocess.STDOUT)
    (RUN/(phase+'_exit.json')).write_text(json.dumps(dict(rc=result.returncode,seconds=time.monotonic()-start,CPU=cores,GiB=24)))
    return result.returncode


if run_r('preflight'): raise SystemExit('Preflight failed; no real object read')
archive=RUN/'preflight_evidence';archive.mkdir()
for file in list(RUN.iterdir()):
    if file.is_file() and (file.name.endswith(('.csv','.csv.gz','.rds')) or file.name in ('actual_UMAP_params.json','harmony_UMAP_params.json','missing_markers.json')):
        shutil.move(str(file),str(archive/file.name))
if run_r('compute'): raise SystemExit('Compute failed; no automatic retry')
(RUN/'worker_finished.json').write_text(json.dumps(dict(complete=True,time=now())))
