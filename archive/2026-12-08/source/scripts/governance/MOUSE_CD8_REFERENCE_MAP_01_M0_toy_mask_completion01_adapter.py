"""Evidence-derived START recovery. No network at import; injectable backend."""
from pathlib import Path
import json,time,hashlib,re
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import save
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_transport_base import SSHBackend as PriorSSHBackend
class Stop(RuntimeError):pass
def payload_hash(payload):return hashlib.sha256(json.dumps(payload,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def events(stdout):
 result=[]
 for line in stdout.splitlines():
  try:
   x=json.loads(line)
   if isinstance(x,dict):result.append(x)
  except ValueError:pass
 return result
def evidence(raw,action):
 stderr=raw.get('stderr');stdout=raw.get('stdout');rc=raw.get('exit_code');ev=events(stdout or '')
 combined=(stderr or '')+'\n'+(stdout or '')
 hard=any(x in combined for x in ('IDENTITY_HARD_CONFLICT','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED','Permission denied','Authentication failed','INPUT_CONFLICT','SOURCE_ALIAS_HASH_CONFLICT','ROOT_OCCUPIED'))
 sent='Sending command:' in (stderr or '')
 started=any(x.get('event')=='STARTED' for x in ev)
 pid_present=any('pid' in x or 'PID' in x or bool(x.get('start')) for x in ev) or bool(re.search(r'\b(?:PID|pid|STARTED)\b',stdout or ''))
 maxstart='Exceeded MaxStartups' in (stderr or '') and 'kex_exchange_identification' in (stderr or '')
 authenticated='Authenticated to ' in (stderr or '')
 proven=(rc==255 and isinstance(stderr,str) and bool(stderr) and isinstance(stdout,str) and maxstart and not authenticated and not sent and not started and not pid_present and not raw.get('timeout',False) and not hard)
 state={'transport_ok':rc==0 and not raw.get('timeout',False),'remote_started':None,'remote_running':None,'remote_completed':None,'state':'UNKNOWN','M0_complete':False,'events':ev,'hard_conflict':hard,'remote_error':False,'source':'raw stdout/stderr/exit','proven_not_sent':proven,'proof':{'exit255':rc==255,'explicit_MaxStartups_identification':maxstart,'Sending_command':sent,'STARTED_event':started,'PID_event':pid_present,'stdout_available':isinstance(stdout,str),'stderr_available':isinstance(stderr,str),'timeout':raw.get('timeout',False)}}
 if hard:state['state']='HARD_CONFLICT';return state
 for x in ev:
  if x.get('event')=='STARTED' and isinstance(x.get('pid'),int) and x['pid']>0 and rc==0:
   state.update(state='STARTED',remote_started=True,remote_running=None,remote_completed=False,pid=x['pid'])
  if x.get('event')=='INSPECTION' and rc==0:
   if x.get('exists') is False:state.update(state='NOT_STARTED',remote_started=False,remote_running=False,remote_completed=False)
   elif x.get('exists') is True:
    exitrec=x.get('exit');alive=x.get('alive')
    if isinstance(exitrec,dict) and exitrec.get('exit_code') in (0,1):
     error=exitrec['exit_code']!=0;state.update(state='REMOTE_ERROR' if error else 'EXITED_SUCCESS',remote_started=True,remote_running=False,remote_completed=True,remote_error=error,exit_receipt=exitrec)
    elif isinstance(exitrec,dict) and isinstance(exitrec.get('exit_code'),int):state.update(state='REMOTE_ERROR',remote_started=True,remote_running=False,remote_completed=True,remote_error=True,exit_receipt=exitrec)
    elif alive is True and isinstance(x.get('start'),dict) and isinstance(x['start'].get('pid'),int):state.update(state='RUNNING',remote_started=True,remote_running=True,remote_completed=False,pid=x['start']['pid'])
    if x.get('errors'):state.update(state='REMOTE_ERROR',remote_error=True)
 if rc not in (0,255,None):state.update(state='REMOTE_ERROR',remote_error=True)
 return state
class Transport:
 def __init__(self,root,backend,sleep=time.sleep):self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True);self.backend=backend;self.sleep=sleep
 def request(self,action,payload=None):
  assert action in ('START','INSPECT_EXISTING','COLLECT')
  if (self.root/'STOP.json').exists():raise Stop('Persistent STOP; explicit recovery required')
  original=action;request_hash=payload_hash(payload)
  if action=='START':
   if (self.root/'start_intent.json').exists():raise Stop('Duplicate START forbidden')
   save(self.root/'start_intent.json',{'request_hash':request_hash,'time':time.time()})
  op=self.root/f'{original}_{time.time_ns()}';op.mkdir()
  for attempt in (1,2):
   actual_payload=payload if action=='START' else None
   raw=self.backend(action,actual_payload);state=evidence(raw,action)
   record={'requested_action':original,'actual_action':action,'attempt':attempt,'request_hash':request_hash,'transmitted_payload_hash':payload_hash(actual_payload),'evidence':state,'raw':raw}
   save(op/f'attempt{attempt}.json',record)
   state.update(actual_action=action,total_attempts=attempt,request_hash=request_hash)
   if state['hard_conflict'] or state['remote_error']:
    save(self.root/'STOP.json',record);raise Stop(state['state'])
   if state['transport_ok']:
    # Success means transport success only. Caller must check state, never just this boolean.
    return state
   if attempt==2:
    save(self.root/'STOP.json',record);raise Stop('Second connection failure; no third action')
   self.sleep(30);save(op/'backoff.json',{'seconds':30,'reason':'PROVEN_NOT_SENT' if state['proven_not_sent'] else 'SENT_OR_UNCERTAIN'})
   if action=='START' and not state['proven_not_sent']:action='INSPECT_EXISTING'
  raise AssertionError('unreachable')
class SSHBackend(PriorSSHBackend):
 def __call__(self,action,payload):
  before=set(self.logs.iterdir());result=super().__call__(action,payload);created=set(self.logs.iterdir())-before
  if len(created)!=1:raise Stop('Cannot unambiguously bind raw logs')
  d=created.pop()
  return {'exit_code':result['exit_code'],'timeout':result['timeout'],'stdout':(d/'stdout.jsonl').read_text(encoding='utf-8',errors='replace'),'stderr':(d/'stderr.log').read_text(encoding='utf-8',errors='replace'),'raw_log_path':str(d),'start':result['start'],'end':result['end']}
