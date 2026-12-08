"""Same bounded SSH policy; distinguish remote command errors from network failures."""
import sys,json,subprocess,time,hashlib,datetime
from pathlib import Path
from HUMAN_CD8_LUO_transport import SSH
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def repair_false_network_stop():
 p=RUN/'CONNECTION_STOP.json';assert p.exists()
 rec=json.loads(p.read_text());err=(RUN/'logs/compute01/1_stderr.log').read_text()
 assert rec['exit_code']==1 and rec['timeout'] is False and rec['stage']=='REMOTE_EXEC'
 assert 'subprocess.TimeoutExpired:' in err and 'Exit status 1' in err and 'Sending command: python3 -' in err
 assert not any(x in err for x in ['Permission denied','HOST IDENTIFICATION HAS CHANGED','Host key verification failed'])
 dest=RUN/'CONNECTION_STOP_false_positive_preserved.json';assert not dest.exists();p.rename(dest)
 (RUN/'transport_classification_repair.json').write_text(json.dumps({'time':now(),'observed':'SSH connected and returned remote command exit 1; supervisor wait(60) timed out, not an SSH connection timeout','action':'Preserve old stop evidence; correct network classification; inspect original R process before any resume','network_budget_reset':False,'scientific_change':False},indent=2))
def request(label,code,timeout=90):
 assert not (RUN/'CONNECTION_STOP.json').exists(),'Network stop: user intervention required'
 d=RUN/'logs'/label;d.mkdir(parents=True,exist_ok=False)
 for a in (1,2):
  start=now();t=time.monotonic();timed=False
  try:
   p=subprocess.run(SSH,input=code.encode(),capture_output=True,timeout=timeout);out,err,rc=p.stdout,p.stderr,p.returncode
  except subprocess.TimeoutExpired as e:out,err,rc=e.stdout or b'',e.stderr or b'',None;timed=True
  (d/f'{a}_stdout.log').write_bytes(out);(d/f'{a}_stderr.log').write_bytes(err)
  es=err.decode(errors='replace');hard=any(x in es for x in ['Permission denied','HOST IDENTIFICATION HAS CHANGED','Host key verification failed'])
  transient=(timed or rc==255) and any(x in es.lower() for x in ['connection closed','connection reset','timed out','maxstartups','timeout'])
  rec={'start':start,'end':now(),'elapsed':time.monotonic()-t,'exit_code':rc,'timeout':timed,'target':'biotrainee.cn:8061','command':'SSH python3 stdin','payload_sha256':hashlib.sha256(code.encode()).hexdigest(),'stage':'REMOTE_EXEC' if 'Sending command:' in es else 'PRE_REMOTE','network_failure':transient or hard}
  (d/f'{a}_receipt.json').write_text(json.dumps(rec,indent=2));print(label,a,rc,flush=True)
  if rc==0:return out
  if hard or a==2 or not transient:
   if hard or transient:(RUN/'CONNECTION_STOP.json').write_text(json.dumps(rec,indent=2))
   raise RuntimeError(f'STOP {label}; no automatic job restart')
  time.sleep(60)
if __name__=='__main__':repair_false_network_stop()
