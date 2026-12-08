"""Bounded GSE309462 archive inspection, then preregistered panel-only coverage.
Never inspects HLA effects, symptom association, or Tpex markers/programs.
"""
from pathlib import Path
import argparse, csv, datetime, hashlib, io, json, os, sys, tarfile, time, urllib.request
import numpy as np
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE309462_MINIMAL_CD8_COVERAGE_01_v1'
SRC=OUT/'sources'
OUT.mkdir(exist_ok=True); SRC.mkdir(exist_ok=True)
BASE='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE309nnn/GSE309462/suppl/'
def stamp(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()
def save(name,obj): (OUT/name).write_text(json.dumps(obj,ensure_ascii=False,indent=2),encoding='utf-8')
def log(obj):
    obj={'time_utc':stamp(),**obj}
    with (OUT/'execution.jsonl').open('a',encoding='utf-8') as f: f.write(json.dumps(obj,ensure_ascii=False)+'\n')
    print(json.dumps(obj,ensure_ascii=False),flush=True)
def files():
    lines=(ROOT/'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1/sources/geo_filelist.txt').read_text().splitlines()
    return [(x[1],int(x[3])) for l in lines if (x:=l.split('\t'))[0]=='File' and '_Sample' in x[1]]
def fetch(number):
    name,size=files()[number-1]; p=SRC/name
    gsm=name.split('_')[0]
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9267nnn/{gsm}/suppl/{name}'
    if p.exists():
        assert p.stat().st_size==size
        log(dict(stage='download_reuse',file=name,bytes=size)); return
    partial=p.with_suffix(p.suffix+'.partial')
    assert not partial.exists(), 'Existing partial: inspect before a bounded retry'
    log(dict(stage='download_start',url=url,expected_bytes=size,attempt=1,source='official SOFT Sample_supplementary_file_1; prior series-path 404 corrected'))
    try:
        with urllib.request.urlopen(url,timeout=60) as r, partial.open('xb') as f:
            status=r.status; headers=dict(r.headers)
            while b:=r.read(1048576): f.write(b)
        assert partial.stat().st_size==size,(partial.stat().st_size,size)
        partial.rename(p)
        log(dict(stage='download_complete',file=name,bytes=size,status=status,sha256=sha(p),headers=headers))
    except Exception as e:
        log(dict(stage='download_failed',file=name,error=repr(e),partial_bytes=partial.stat().st_size if partial.exists() else 0)); raise
def inspect():
    rows=[]
    for name,size in files():
        p=SRC/name
        if not p.exists(): continue
        with tarfile.open(p,'r:gz') as t:
            for m in t.getmembers():
                rows.append(dict(archive=name,member=m.name,bytes=m.size,type='file' if m.isfile() else 'directory'))
    save('archive_inventory.json',rows)
    for r in rows: print(r)
def main():
    a=argparse.ArgumentParser(); a.add_argument('mode',choices=['fetch','fetch_remaining','inspect','environment']); a.add_argument('--sample',type=int); v=a.parse_args()
    if v.mode=='fetch': fetch(v.sample)
    elif v.mode=='fetch_remaining':
        # Two independent files in flight; no retries here, no new requests after failure.
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=2) as pool:
            for start in range(2,13,2):
                fs=[pool.submit(fetch,i) for i in range(start,min(start+2,13))]
                for f in fs: f.result()
    elif v.mode=='inspect': inspect()
    else:
        x=np.array([[1,0,2],[0,1,0]],dtype=np.int64); assert x.sum()==4 and (x>0).sum()==3
        b=io.BytesIO()
        with tarfile.open(fileobj=b,mode='w:gz') as t:
            m=tarfile.TarInfo('toy.txt'); m.size=4; t.addfile(m,io.BytesIO(b'test'))
        b.seek(0)
        with tarfile.open(fileobj=b,mode='r:gz') as t: assert t.extractfile('toy.txt').read()==b'test'
        save('environment_preflight.json',dict(time_utc=stamp(),python=sys.version,executable=sys.executable,numpy=np.__version__,synthetic_checks='PASS',expression_read=False,workers=2,internal_threads=1,memory_budget_GB=2))
        log(dict(stage='environment',status='PASS'))
if __name__=='__main__': main()
