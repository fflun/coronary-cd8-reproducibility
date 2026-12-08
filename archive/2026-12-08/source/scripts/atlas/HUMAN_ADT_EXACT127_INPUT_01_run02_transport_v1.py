"""Single-executor sequential SSH transport. No automatic retries or alternate source."""
from pathlib import Path
import json, hashlib, subprocess, base64, datetime, sys, os
ROOT=Path(__file__).resolve().parents[2];os.chdir(ROOT)
OUT=Path('results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02')
FREEZE=Path('results/tables/HUMAN-ADT-EXACT127-INPUT-01_run02_freeze_v1.json')
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02'
SOURCE='/home/data/t130627/coronary_Tcell/GSE314596_CD8_purified.rds'
SSH=['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=12','-o','ConnectionAttempts=1','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','-o','ServerAliveInterval=30','-o','ServerAliveCountMax=3','t130627@biotrainee.cn']
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def fp(p):
 p=Path(p);assert p.suffix.lower()!='.rds'
 return dict(path=p.as_posix(),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
def save(p,x):
 with Path(p).open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
def call(code,phase,timeout=90):
 cmd="python3 -c \"import base64;exec(base64.b64decode('"+base64.b64encode(code.encode()).decode()+"'))\""
 started=now()
 p=subprocess.run(SSH+[cmd],capture_output=True,timeout=timeout)
 (OUT/'logs'/(phase+'.stdout')).write_bytes(p.stdout);(OUT/'logs'/(phase+'.stderr')).write_bytes(p.stderr)
 save(OUT/'logs'/(phase+'_receipt.json'),dict(start=started,end=now(),argv=SSH+['[HASH_BOUND_BASE64_REMOTE_CODE]'],remote_code_sha256=hashlib.sha256(code.encode()).hexdigest(),exit_code=p.returncode,attempts=1,remote_state='RECEIPT_AVAILABLE' if p.returncode==0 else 'UNKNOWN_OR_FAILED_SEE_STDERR'))
 if p.returncode:raise RuntimeError('TRANSPORT_STOP '+p.stderr.decode(errors='replace'))
 return json.loads(p.stdout)
def prepare():
 assert not OUT.exists()
 assert fp(FREEZE)['sha256']=='7ad68fbe0f63cb78a04b7180ddb11b2249f974f42b5c1378095262cee96bd1e6'
 f=json.loads(FREEZE.read_text(encoding='utf-8-sig'));assert len(f['inputs'])==55
 for a in f['inputs']:assert fp(a['path'])==a,a['path']
 for d in ['inputs','tables','logs']:(OUT/d).mkdir(parents=True)
 save(OUT/'inputs/input_pre.json',f['inputs']);save(OUT/'inputs/run02_freeze_binding.json',fp(FREEZE))
 save(OUT/'inputs/reused_query_pair.json',[fp('results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/'+n) for n in ['query_membership_prelock.csv','frozen_pair_trace_prelock.csv']])
 code=r'''
import os,socket,pathlib,hashlib,json,subprocess,datetime
source=pathlib.Path(SOURCE);out=pathlib.Path(REMOTE)
assert not out.exists(),'OUTPUT_ALREADY_EXISTS'
host=socket.gethostname();assert host=='staru06-server','HOST_CONFLICT'
processes=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,args='],text=True).splitlines()
related=[x for x in processes if ('HUMAN_ADT_EXACT127_INPUT_01_run02_extract' in x or 'HUMAN_ADT_EXACT127_INPUT_01_run02_supervisor' in x)]
assert not related,'RELATED_PROCESS_EXISTS'
mem=int(next(x.split()[1] for x in pathlib.Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')))*1024
assert mem>=8*1024**3,'INSUFFICIENT_FREE_MEMORY'
a=source.stat();md5=hashlib.md5();sha=hashlib.sha256()
with source.open('rb') as f:
 for b in iter(lambda:f.read(8*1024**2),b''):md5.update(b);sha.update(b)
b=source.stat();assert (a.st_size,a.st_mtime_ns)==(b.st_size,b.st_mtime_ns),'SOURCE_CHANGED_DURING_HASH'
assert a.st_size==619846545 and md5.hexdigest()=='c50a5dab489cba5480310782128843c5','SOURCE_VERSION_CONFLICT'
print(json.dumps(dict(status='LIVE_SOURCE_PREFLIGHT_PASS',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),hostname=host,source=str(source),bytes=a.st_size,mtime_epoch=a.st_mtime,mtime_ns=a.st_mtime_ns,md5=md5.hexdigest(),sha256=sha.hexdigest(),MemAvailable=mem,load=os.getloadavg(),affinity_cpus=len(os.sched_getaffinity(0)),related_processes=related,remote_output_absent=True,RDS_reads=0)))
'''.replace('SOURCE',repr(SOURCE)).replace('REMOTE',repr(REMOTE))
 # Literal replacement is only for the two constants; no shell-generated file operations.
 result=call(code,'live_preflight01');save(OUT/'logs/source_live_pre.json',result);print(json.dumps(result))
if __name__=='__main__':
 if sys.argv[1]=='prepare':prepare()
