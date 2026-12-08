"""Local implementation correction: constants assigned, never global text replacement.
Preserves v1 parser error and the existing prepared run02. No readRDS here.
"""
import sys, json
sys.dont_write_bytecode=True
import HUMAN_ADT_EXACT127_INPUT_01_run02_transport_v1 as t
f=json.loads(t.FREEZE.read_text(encoding='utf-8-sig'))
for a in f['inputs']:assert t.fp(a['path'])==a,a['path']
assert (t.OUT/'logs/live_preflight01.stderr').exists()
assert not (t.OUT/'logs/source_live_pre.json').exists()
code='SOURCE='+repr(t.SOURCE)+'\nREMOTE='+repr(t.REMOTE)+'\n'+r'''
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
'''
compile(code,'remote_preflight_v2','exec')
result=t.call(code,'live_preflight02');t.save(t.OUT/'logs/source_live_pre.json',result)
print(json.dumps(result))
