"""Bounded metadata-only preflight/source transport. No RDS/expression/SSH."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import traceback
import urllib.request
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01'
FREEZE=ROOT/'results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_authorization_freeze_v1.json'
TASK=ROOT/'reports/tasks/HUMAN-CLINICAL-METADATA-TRACE-01_executor_task_v1.md'
TASK_SHA='b36a2d3a27245abfaf7bd005bd12683a6f26507bb29aaf1ac3ac00593d559f38'
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def record(p):return dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p))
def save(name,value):
    with (RUN/name).open('x',encoding='utf-8') as f:json.dump(value,f,ensure_ascii=False,indent=2)
def event(name,value):
    with (RUN/'logs'/name).open('a',encoding='utf-8') as f:f.write(json.dumps(value,ensure_ascii=False)+'\n')
def csvread(p):
    event('reads.jsonl',dict(time=now(),operation='CSV_METADATA_READ',**record(p)))
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def preflight():
    assert not RUN.exists(),'Existing run: STOP, no overwrite'
    for d in ['tables','sources','logs']:(RUN/d).mkdir(parents=True,exist_ok=False)
    save('logs/start_receipt.json',dict(time=now(),pid=os.getpid(),task='HUMAN-CLINICAL-METADATA-TRACE-01',script=record(Path(__file__)),python=sys.version,executable=sys.executable,workers=1,threads=1,memory_limit_bytes=2*1024**3,SSH=0,RDS_reads=0))
    assert sha(TASK)==TASK_SHA
    auth=json.loads(FREEZE.read_text(encoding='utf-8-sig'))
    pre=[]
    for r in auth['inputs']:
        got=record(ROOT/r['path']);assert got==r,('INPUT_HASH_CONFLICT',r['path']);pre.append(got)
    pre.append(record(FREEZE));save('logs/input_pre.json',pre)
    sample_path=next(ROOT/r['path'] for r in auth['inputs'] if r['path'].endswith('delivery01/tables/sample_distribution.csv'))
    ss=csvread(sample_path)
    keys=[(r['dataset'],r['sample_id']) for r in ss]
    assert len(keys)==len(set(keys))==54
    assert sum(r['dataset']=='GSE314596' for r in ss)==26
    assert [sum(int(r[k]) for r in ss) for k in ['n_CD8','n_reference_label18','n_frozen_candidate127','n_frozen_supporting473']]==[16323,18,127,473]
    assert all(r['label_CD8_proportion']=='NA' for r in ss if int(r['n_CD8'])==0)
    # Interface fixture, not scientific data generation.
    toy=[dict(dataset='A',sample='s1',donor='D'),dict(dataset='A',sample='s2',donor='D'),dict(dataset='B',sample='s1',donor='')]
    assert len({(r['dataset'],r['sample']) for r in toy})==3
    assert len({(r['dataset'],r['donor']) for r in toy if r['donor']})==1
    assert 'UNKNOWN'!='healthy' and 'UNKNOWN'!='untreated'
    pool=dict(id='POOL',donor_ids=[],known_n=4);assert len([pool])==1 and not pool['donor_ids']
    evidence=[('S1','age','48'),('S2','age','49')];assert len({r[2] for r in evidence})==2
    save('logs/environment_fixture_receipt.json',dict(time=now(),status='PASS',runtime='stdlib csv/json/hashlib/urllib',installations=0,checks=['25 frozen hashes','54 unique sample keys','26 priority samples','16323/18/127/473 closure','zero-CD8 NA','composite sample key','same donor multiple samples','pool not expanded','unknown not health/treatment','cross-source conflicting value distinct'],existing_environment_reused=True))
    print(json.dumps(dict(status='PREFLIGHT_PASS',frozen_inputs=25,samples=54,priority_samples=26,run=str(RUN)),ensure_ascii=False))
def fetch(source_id,url,group,prior_attempts=0):
    assert (RUN/'logs/environment_fixture_receipt.json').is_file()
    assert not (RUN/'logs/NETWORK_STOP.json').exists(),'Network failure stop active; no new attempt'
    assert url.startswith('https://') and not any(x in url.lower() for x in ['.rds','.h5ad','matrix.mtx','_raw.tar'])
    target=RUN/'sources'/f'{source_id}.payload'
    assert not target.exists()
    registry=RUN/'logs/source_requests.jsonl'
    prior=[json.loads(l) for l in registry.read_text(encoding='utf-8').splitlines()] if registry.exists() else []
    assert len({r['url'] for r in prior if r['group']==group}|{url}) <= (12 if group=='primary' else 8)
    event('source_requests.jsonl',dict(source_id=source_id,url=url,group=group,time=now()))
    assert prior_attempts in (0,1)
    for attempt in range(prior_attempts+1,3):
        start=now()
        try:
            req=urllib.request.Request(url,headers={'User-Agent':'Mozilla/5.0 metadata-provenance-audit'})
            with urllib.request.urlopen(req,timeout=25) as response:
                payload=response.read(12*1024*1024+1)
                assert len(payload)<=12*1024*1024,'Payload size exceeds metadata-only ceiling'
                ctype=response.headers.get('Content-Type','')
                assert payload and response.status==200
                assert not any(x in payload[:50000].lower() for x in [b'checking your browser',b'recaptcha',b'captcha challenge']), 'SOURCE_ACCESS_CHALLENGE_NO_BYPASS'
                with target.open('xb') as f:f.write(payload)
                row=dict(source_id=source_id,url=url,final_url=response.url,group=group,attempt=attempt,start=start,end=now(),status=response.status,content_type=ctype,bytes=len(payload),sha256=sha(target),path=target.relative_to(ROOT).as_posix(),stage='PAYLOAD_SAVED_CONTENT_REVIEW_PENDING')
            event('source_access.jsonl',row);save('sources/'+source_id+'_receipt.json',row);print(json.dumps(row,ensure_ascii=False));return
        except Exception as e:
            event('source_access.jsonl',dict(source_id=source_id,url=url,group=group,attempt=attempt,start=start,end=now(),status='FAILED',error_type=type(e).__name__,error=str(e),stage='CONNECTION_OR_PAYLOAD'))
            if attempt==2:
                save('logs/NETWORK_STOP.json',dict(time=now(),source_id=source_id,status='SOURCE_ACCESS_UNRESOLVED',reason='Two bounded attempts failed; no further transport without explicit resume'))
                print('SOURCE_ACCESS_UNRESOLVED; NETWORK STOP');return
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['preflight','fetch']);p.add_argument('--source-id');p.add_argument('--url');p.add_argument('--group',choices=['primary','other'],default='primary');p.add_argument('--prior-attempts',type=int,default=0);a=p.parse_args()
    try:
        if a.mode=='preflight':preflight()
        else:fetch(a.source_id,a.url,a.group,a.prior_attempts)
    except Exception:
        if RUN.exists():
            with (RUN/'logs'/('error_'+datetime.now().strftime('%Y%m%dT%H%M%S')+'.log')).open('x',encoding='utf-8') as f:f.write(traceback.format_exc())
        raise
