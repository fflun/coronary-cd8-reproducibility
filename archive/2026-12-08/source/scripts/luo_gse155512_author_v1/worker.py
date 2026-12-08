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
cores = sorted(os.sched_getaffinity(0))[:4]
os.sched_setaffinity(0, cores)
resource.setrlimit(resource.RLIMIT_AS, (64*1024**3,64*1024**3))
os.environ.update(OPENBLAS_NUM_THREADS='4',MKL_NUM_THREADS='4',OMP_NUM_THREADS='4',NUMBA_NUM_THREADS='1')

def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()

def run_r(phase):
    start = time.monotonic()
    with (RUN/(phase+'.log')).open('x') as log:
        result = subprocess.run(['/usr/local/bin/Rscript','pipeline.R',phase,str(RUN)],stdout=log,stderr=subprocess.STDOUT)
    (RUN/(phase+'_exit.json')).write_text(json.dumps(dict(rc=result.returncode,seconds=time.monotonic()-start,CPU=cores,GiB=64)))
    return result.returncode

def download(sample):
    folder = RUN/'inputs'
    folder.mkdir(exist_ok=True)
    target = folder/sample['filename']
    partial = target.with_suffix(target.suffix+'.partial')
    receipt_path = folder/(sample['gsm']+'_download.json')
    assert not target.exists(), 'Existing complete input requires receipt reconciliation'
    attempts = []
    for attempt in (1,2):
        record = dict(start=now(),attempt=attempt,url=sample['url'])
        try:
            with urllib.request.urlopen(sample['url'],timeout=45) as response:
                record.update(http_status=response.status,content_length=response.headers.get('Content-Length'),etag=response.headers.get('ETag'),last_modified=response.headers.get('Last-Modified'))
                expected = int(record['content_length']) if record['content_length'] else None
                with partial.open('wb') as stream:
                    while chunk := response.read(1024*1024):
                        stream.write(chunk)
            size = partial.stat().st_size
            if expected is not None:
                assert size == expected, 'HTTP length mismatch'
            with gzip.open(partial,'rb') as stream:
                while stream.read(1024*1024):
                    pass
            digest = hashlib.sha256(partial.read_bytes()).hexdigest()
            partial.rename(target)
            record.update(end=now(),status='COMPLETE',bytes=size,sha256=digest,gzip_CRC='PASS')
            attempts.append(record)
            receipt_path.write_text(json.dumps(attempts,indent=2))
            return dict(gsm=sample['gsm'],filename=sample['filename'],bytes=size,sha256=digest)
        except Exception as error:
            record.update(end=now(),status='FAILED',error_type=type(error).__name__,error=str(error))
            attempts.append(record)
            receipt_path.write_text(json.dumps(attempts,indent=2))
            hard = isinstance(error,urllib.error.HTTPError) and error.code in (401,403,404)
            if partial.exists():
                shutil.move(str(partial),str(partial)+f'.failed{attempt}')
            if hard or attempt == 2:
                (RUN/'DOWNLOAD_STOP.json').write_text(json.dumps(record,indent=2))
                raise
            time.sleep(60)

if run_r('preflight'):
    raise SystemExit('Synthetic preflight failed; investigate before any scientific computation')
archive = RUN/'preflight_evidence'
archive.mkdir()
for file in list(RUN.iterdir()):
    if file.is_file() and (file.name.endswith(('.csv','.csv.gz','.rds')) or file.name in ('QC_receipt.json','actual_UMAP_params.json','missing_markers.json')):
        shutil.move(str(file),str(archive/file.name))
with ThreadPoolExecutor(max_workers=2) as executor:
    receipts = list(executor.map(download,CONFIG['samples']))
(RUN/'download_complete.json').write_text(json.dumps(receipts,indent=2))
if run_r('compute'):
    raise SystemExit('Scientific computation failed; checkpoint and logs retained')
(RUN/'worker_finished.json').write_text(json.dumps(dict(complete=True,time=now())))
