"""Single-session, acquisition-only continuation. No environment/toy invocation."""
from pathlib import Path
import os,sys,json,time,datetime,hashlib,urllib.request,urllib.error,re,subprocess,shutil,signal
URL='https://ndownloader.figshare.com/files/41398167'
REF=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/data/references/MOUSE_CD8_REFERENCE_MAP_01_v1/ref_TILAtlas_mouse_v1.rds')
QUERY=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds')
ROOT=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01')
ENV=ROOT/'m0_toy_mask_completion01_remote'
ENV_SHA='0ff9c6fd56d0f94e0b7a48e7b5e572cccff2500c43071d6dbaed42b1f630ce1b'
SCHEMA_SHA='f4503c2bf48dad6e0eff4d1c752d7495412b3f73c05abbc07ae4e7479b524ee2'
RSIZE=495696162;RMD5='679c7fe3cb1737e43cc2f84350331253';QSIZE=22419160;QSHA='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def save(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
def digest(p,algorithm='sha256'):
 h=hashlib.new(algorithm)
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def check(p,size,md5=None,sha=None):
 assert p.is_file() and p.stat().st_size==size,'FILE_BYTES_CONFLICT'
 if md5:assert digest(p,'md5')==md5,'FILE_MD5_CONFLICT'
 h=digest(p);assert sha is None or h==sha,'FILE_SHA_CONFLICT'
 return {'path':str(p),'bytes':size,'md5':digest(p,'md5') if md5 else None,'sha256':h}
def clean_body(data):
 s=data.decode('utf-8','replace')
 return re.sub(r'(?i)((?:token|secret|signature|credential|cookie|authorization|x-amz-[a-z-]+)\s*[=:]\s*)[^\s<>&"\']+',r'\1[REDACTED]',s)
def obtain(target,partial,size,md5,fetch=urllib.request.urlopen,cap=900):
 rec={'url':URL,'start':now(),'GET_attempts':0,'retry_budget':0,'cache_exists':target.exists()}
 if target.exists():
  result=check(target,size,md5);rec.update(status='PASS',cache_reused=True,end=now());return result,rec
 assert not partial.exists(),'UNKNOWN_RESUME02_PARTIAL'
 target.parent.mkdir(parents=True,exist_ok=True);rec['GET_attempts']=1;t=time.monotonic()
 try:
  with fetch(URL,timeout=30) as response,partial.open('xb') as f:
   rec['http_status']=getattr(response,'status',200);rec['safe_headers']={k:response.headers.get(k) for k in ('Content-Type','Date','Server') if response.headers.get(k)}
   total=0
   while True:
    if time.monotonic()-t>cap:raise TimeoutError('SINGLE_ACQUISITION_900S_CAP')
    b=response.read(1048576)
    if not b:break
    total+=len(b);assert total<=size,'REFERENCE_OVERSIZE';f.write(b)
  result=check(partial,size,md5);os.link(partial,target);result['path']=str(target)
  rec.update(status='PASS',end=now(),cache_reused=False,bytes=total);return result,rec
 except Exception as e:
  rec.update(status='RETURN',end=now(),error_type=type(e).__name__,error=str(e),error_stage='http_access_or_stream_or_integrity',partial_bytes=partial.stat().st_size if partial.exists() else 0)
  if isinstance(e,urllib.error.HTTPError):
   rec['http_status']=e.code;rec['safe_headers']={k:e.headers.get(k) for k in ('Content-Type','Date','Server') if e.headers and e.headers.get(k)}
   try:rec['bounded_body_redacted']=clean_body(e.read(4096));rec['body_limit_bytes']=4096
   except Exception:rec['bounded_body_redacted']='UNKNOWN_BODY_UNAVAILABLE'
  else:rec['bounded_body_redacted']='UNKNOWN_NOT_HTTP_RESPONSE'
  error=RuntimeError('SINGLE_ATTEMPT_RETURN');error.receipt=rec;raise error from e
def ordered(acquire,schema,query_hash):
 r=acquire();s=schema(r);q=query_hash();return r,s,q
def execute(run):
 run=Path(run);phase='source_environment_reuse'
 try:
  assert run==ROOT/'m0_local_reference_stage03','ROOT_CONFLICT'
  for name in ('input','preflight','sources','tables','reports'): (run/name).mkdir(exist_ok=True)
  assert digest(ENV/'preflight/environment_receipt.json')==ENV_SHA
  gate=json.loads((ENV/'preflight/environment_receipt.json').read_text());assert gate['status']=='PASS' and gate['query_reads']==0
  oldexit=json.loads((ENV/'logs/worker_exit.json').read_text());assert oldexit['exit_code']==1
  for pid in (oldexit['pid'],gate['pid']):assert not (Path('/proc')/str(pid)).exists(),'PRIOR_PID_STILL_EXISTS'
  assert digest(run/'code/schema.R')==SCHEMA_SHA
  copied=[]
  for rel in ('preflight/environment_receipt.json','preflight/ortholog_table_receipt.json','sources/utils.R'):
   src=ENV/rel;dest=run/rel;b=src.read_bytes()
   if rel.endswith('utils.R'):assert hashlib.sha256(b).hexdigest()=='5bfb5f554e2de2b595c5d84b8679a2b41f16b32297b53c97c014cd89f5cd9e93'
   with dest.open('xb') as f:f.write(b)
   copied.append({'source':str(src),'copy':rel,'bytes':len(b),'sha256':digest(dest),'action':'REUSED_NOT_RERUN'})
  save(run/'input/environment_reuse_receipt.json',{'accepted_env_pid':gate['pid'],'source_sha256':ENV_SHA,'source_worker_exit':oldexit,'copied':copied,'environment_invocations':0,'toy_invocations':0})
  def acquire():
   nonlocal phase
   phase='single_fixed_reference_GET'
   try:r,rec=obtain(REF,REF.with_name(REF.name+'.resume02.partial'),RSIZE,RMD5)
   except Exception as e:
    save(run/'logs/reference_acquisition.json',getattr(e,'receipt',{'status':'RETURN','GET_attempts':0,'error':repr(e),'stage':'cache_or_partial_conflict'}));raise
   save(run/'logs/reference_acquisition.json',rec);r.update(status='PASS',source_url=URL,cache_reused=rec['cache_exists']);save(run/'input/reference_file_receipt.json',r);return r
  def schema(ref):
   nonlocal phase
   phase='reference_schema_once'
   with (run/'logs/schema_stdout.log').open('xb') as so,(run/'logs/schema_stderr.log').open('xb') as se:
    p=subprocess.Popen(['/usr/bin/time','-v','/usr/local/bin/Rscript',str(run/'code/schema.R'),str(run),str(REF)],stdout=so,stderr=se,start_new_session=True,env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1'))
    save(run/'logs/schema_start.json',{'pid':p.pid,'start':now()})
    try:rc=p.wait(timeout=450)
    except subprocess.TimeoutExpired:
     assert os.getpgid(p.pid)==p.pid,'PROCESS_GROUP_BINDING_CONFLICT'
     os.killpg(p.pid,signal.SIGKILL);p.wait();save(run/'logs/schema_timeout.json',{'pid':p.pid,'pgid':p.pid,'exit_code':p.returncode,'timeout_seconds':450});raise
   save(run/'logs/schema_exit.json',{'pid':p.pid,'exit_code':rc,'end':now()});assert rc==0,'SCHEMA_RETURN_NO_REREAD'
   result=json.loads((run/'tables/reference_contract.json').read_text());assert result['status']=='PASS';return result
  def query_hash():
   nonlocal phase
   phase='query_file_hash_only';q=check(QUERY,QSIZE,sha=QSHA);q.update(status='PASS',query_RDS_reads=0);save(run/'input/query_file_hash_receipt.json',q);return q
  r,s,q=ordered(acquire,schema,query_hash)
  save(run/'input/remote_pre_post.json',{'reference_pre':r,'reference_post':check(REF,RSIZE,RMD5,r['sha256']),'query_pre':q,'query_post':check(QUERY,QSIZE,sha=QSHA),'unchanged':True,'query_RDS_reads':0})
  save(run/'logs/result.json',{'status':'INPUT_CHECKS_COMPLETE_PENDING_COLLECTION','reference_reads':1,'query_reads':0})
 except Exception as e:
  save(run/'logs/error.json',{'status':'RETURN','phase':phase,'error':repr(e),'query_reads':0,'time':now()});raise

def obtain(target,partial,size,md5):
 result=check(target,size,md5,STAGED_SHA)
 return result,{'status':'PASS','source':'USER_LOCAL_VERIFIED_UPLOAD','GET_attempts':0,'cache_exists':True,'cache_reused':True,'time':now()}
