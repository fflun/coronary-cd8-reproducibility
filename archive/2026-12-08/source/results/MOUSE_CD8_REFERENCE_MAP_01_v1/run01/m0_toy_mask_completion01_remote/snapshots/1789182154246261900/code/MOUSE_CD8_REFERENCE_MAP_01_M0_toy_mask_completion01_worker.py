"""Prepared FUTURE remote M0 worker. Not executed by local tests."""
from pathlib import Path
import sys,os,json,subprocess,time,datetime,urllib.request,hashlib,difflib
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import *
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def verified_hash(path,size,sha256=None,md5=None):
 p=Path(path);assert p.is_file() and p.stat().st_size==size,'FILE_SIZE_CONFLICT'
 if md5:assert digest_file(p,'md5')==md5,'MD5_CONFLICT'
 h=digest_file(p);assert sha256 is None or h==sha256,'SHA256_CONFLICT'
 return {'path':str(p),'bytes':size,'sha256':h,'md5':digest_file(p,'md5') if md5 else None,'time':now()}
def run_r(run,stage,script,args):
 env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1')
 with (run/f'logs/{stage}_stdout.log').open('xb') as so,(run/f'logs/{stage}_stderr.log').open('xb') as se:
  p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(script),*args],stdout=so,stderr=se,env=env)
  save(run/f'logs/{stage}_start.json',{'pid':p.pid,'start':now(),'threads':1,'RDS_query_reads':0})
  rc=p.wait()
 save(run/f'logs/{stage}_exit.json',{'pid':p.pid,'exit_code':rc,'end':now()});assert rc==0,f'{stage}_R_ERROR_NO_RETRY'
def acquire_reference(run):
 target=Path(REF);attempts=[]
 if target.exists():
  r=verified_hash(target,RSIZE,md5=RMD5);r.update(status='PASS',source_url=URL,actual_url=None,cache_reused=True)
  save(run/'logs/reference_acquisition.json',{'mode':'cache_verified','attempts':[]});save(run/'input/reference_file_receipt.json',r);return r
 target.parent.mkdir(parents=True,exist_ok=True)
 for i in (1,2):
  partial=target.with_name(target.name+f'.attempt{i:02d}.partial');entry={'attempt':i,'start':now(),'url':URL,'partial':str(partial)}
  try:
   assert not partial.exists(),'UNKNOWN_EXISTING_PARTIAL'
   started=time.monotonic()
   with urllib.request.urlopen(URL,timeout=30) as response,partial.open('xb') as f:
    entry['actual_url']=response.geturl();entry['content_type']=response.headers.get('Content-Type');total=0
    while True:
     if time.monotonic()-started>900:raise TimeoutError('BOUNDED_DOWNLOAD_900S')
     block=response.read(1024*1024)
     if not block:break
     total+=len(block);assert total<=RSIZE,'REFERENCE_OVERSIZE';f.write(block)
   r=verified_hash(partial,RSIZE,md5=RMD5)
   os.link(partial,target) # atomic no-overwrite promotion; partial retained as evidence
   r.update(path=str(target),status='PASS',source_url=URL,actual_url=entry['actual_url'],cache_reused=False)
   entry.update(end=now(),status='PASS',bytes=total);attempts.append(entry)
   save(run/'logs/reference_acquisition.json',{'mode':'fixed_url','attempts':attempts});save(run/'input/reference_file_receipt.json',r);return r
  except Exception as e:
   entry.update(end=now(),status='FAIL',error=repr(e),partial_bytes=partial.stat().st_size if partial.exists() else 0);attempts.append(entry)
   save(run/f'logs/reference_attempt{i}.json',entry)
   # A file/hash conflict is not repaired by requesting another model or downloading again.
   if isinstance(e,AssertionError) or i==2:
    save(run/'logs/reference_acquisition.json',{'status':'RETURN','attempts':attempts});raise
   time.sleep(30)
 raise AssertionError('unreachable')
def execute(run):
 run=Path(run);phase='source'
 try:
  assert str(run)==REMOTE,'RUN_ROOT_CONFLICT'
  for d in ('input','tables','sources','preflight','reports'): (run/d).mkdir(exist_ok=True)
  old=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/sources/pinned_main.R')
  source=run/'sources/main.R';assert digest_file(source)==MAIN_SHA and digest_file(run/'sources/utils.R')==UTILS_SHA
  if old.exists():assert digest_file(old)==MAIN_SHA,'SOURCE_ALIAS_HASH_CONFLICT'
  save(run/'input/source_file_receipt.json',{'alias':str(old),'alias_exists':old.exists(),'alias_sha256':digest_file(old) if old.exists() else None,'staged_main_sha256':digest_file(source),'staged_utils_sha256':digest_file(run/'sources/utils.R'),'provenance':'hash-bound original local sources'})
  phase='environment';run_r(run,'env',run/'code/env_body.R',[str(run)])
  gate=json.loads((run/'preflight/environment_receipt.json').read_text());assert gate['status']=='PASS' and gate['query_reads']==0 and gate['reference_reads']==0
  a=(run/'preflight/author_cellstate_predict.R').read_text().splitlines(True);b=(run/'preflight/capture_cellstate_predict.R').read_text().splitlines(True)
  (run/'preflight/function_diff.txt').write_text(''.join(difflib.unified_diff(a,b,fromfile='author',tofile='capture')),encoding='utf-8')
  phase='reference_acquisition';rpre=acquire_reference(run)
  phase='reference_schema';run_r(run,'schema',run/'code/schema.R',[str(run),REF])
  assert json.loads((run/'tables/reference_contract.json').read_text())['status']=='PASS'
  phase='query_file_hash';qpre=verified_hash(QUERY,QSIZE,QSHA);qpre.update(status='PASS',query_RDS_reads=0);save(run/'input/query_file_hash_receipt.json',qpre)
  qpost=verified_hash(QUERY,QSIZE,QSHA);rpost=verified_hash(REF,RSIZE,rpre['sha256'],RMD5)
  save(run/'input/remote_pre_post.json',{'query_pre':qpre,'query_post':qpost,'reference_pre':rpre,'reference_post':rpost,'unchanged':True,'query_RDS_reads':0})
  phase='report'
  (run/'reports/M0_executor_evidence.md').write_text('# M0 remote evidence\n\nRemote stages completed; final collection/integrity/actual worker exit validation pending. Reference SHA256: '+rpre['sha256']+'\nQuery SHA256: '+QSHA+'\nquery_RDS_reads=0; reference_RDS_reads=1.\nM1-M4/Mapping/classification NOT_EXECUTED. Await Controller reference lock after complete collection.\n',encoding='utf-8')
  save(run/'logs/worker_result.json',{'status':'REMOTE_STAGES_COMPLETE_PENDING_ACTUAL_EXIT_AND_COLLECTION','end':now(),'query_reads':0,'reference_reads':1})
 except Exception as e:
  save(run/'logs/worker_error.json',{'status':'RETURN','phase':phase,'error':repr(e),'time':now(),'query_reads':0});raise
def supervise(run):
 run=Path(run)
 with (run/'logs/worker_stdout.log').open('xb') as so,(run/'logs/worker_stderr.log').open('xb') as se:
  p=subprocess.Popen([sys.executable,__file__,'execute',str(run)],stdout=so,stderr=se)
  save(run/'logs/worker_start.json',{'pid':p.pid,'supervisor_pid':os.getpid(),'start':now()});rc=p.wait()
 save(run/'logs/worker_exit.json',{'pid':p.pid,'exit_code':rc,'end':now()})
if __name__=='__main__':
 assert len(sys.argv)==3,'MODE_AND_RUN_REQUIRED'
 assert os.name=='posix','FUTURE_REMOTE_ONLY'
 if sys.argv[1]=='supervise':supervise(sys.argv[2])
 elif sys.argv[1]=='execute':execute(sys.argv[2])
 else:raise ValueError('unsupported mode')
