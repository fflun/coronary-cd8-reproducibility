"""Single-purpose bounded SSH operations, global persistent two-failure stop lock."""
from pathlib import Path,PurePosixPath
import base64,hashlib,json,subprocess,time,datetime,sys
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01';D=RUN/'env_ir2/resume01'
STOP=D/'STOP_AWAITING_USER_CHECK.json'
def valid_key(k):return '\\' not in k and not PurePosixPath(k).is_absolute() and '..' not in PurePosixPath(k).parts
def run_operation(op,probe):
 assert not STOP.exists(),'Persistent stop: user check required'
 out=D/'logs'/op;out.mkdir(exist_ok=False)
 for attempt in [1,2]:
  a=out/f'attempt{attempt}';a.mkdir();t=time.monotonic()
  cmd=['ssh','-vvv','-p','8061','-o','BatchMode=yes','-o','ConnectionAttempts=1','-o','ConnectTimeout=12','-o','StrictHostKeyChecking=yes','-o','UpdateHostKeys=no','t130627@biotrainee.cn','python3','-']
  r={'operation_id':op,'attempt':attempt,'start_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'start_local':datetime.datetime.now().astimezone().isoformat(),'argv':cmd}
  with (a/'stdout.jsonl').open('xb') as so,(a/'protocol.log').open('xb') as se:
   try:p=subprocess.run(cmd,input=probe.encode(),stdout=so,stderr=se,timeout=180);r.update(ssh_exit=p.returncode,timeout=False)
   except subprocess.TimeoutExpired:r.update(ssh_exit=None,timeout=True)
  r.update(elapsed=time.monotonic()-t,end_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
  protocol=(a/'protocol.log').read_text(errors='replace');r['exec_confirmed']='Sending command:' in protocol
  r['last_stage']='exec' if r['exec_confirmed'] else ('banner/MaxStartups' if 'Exceeded MaxStartups' in protocol else 'UNKNOWN')
  (a/'receipt.json').write_text(json.dumps(r,indent=2))
  for line in (a/'stdout.jsonl').read_text(errors='replace').splitlines():
   try:x=json.loads(line)
   except ValueError:continue
   if x.get('event')=='FILE':
    k=x['path'];assert valid_key(k);b=base64.b64decode(x['b64']);assert hashlib.sha256(b).hexdigest()==x['sha256'];dest=a/'snapshot'/k;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(b)
   else:print(json.dumps(x),flush=True)
  print(json.dumps(r),flush=True)
  if r['ssh_exit']==0:return a
  hard=any(s in protocol for s in ['REMOTE HOST IDENTIFICATION HAS CHANGED','Permission denied (','Host key verification failed'])
  if r['exec_confirmed'] and r['ssh_exit'] not in [255,None]:raise RuntimeError('Remote program failed, not a connection retry')
  if attempt==2 or hard:
   STOP.write_text(json.dumps(r,indent=2));raise RuntimeError('STOP_AWAITING_USER_CHECK')
  t=time.monotonic();time.sleep(60);(out/'backoff.json').write_text(json.dumps({'observed_seconds':time.monotonic()-t}));
 raise AssertionError('unreachable')
if __name__=='__main__':
 op=sys.argv[1];probe=Path(sys.argv[2]).read_text(encoding='utf-8');run_operation(op,probe)
