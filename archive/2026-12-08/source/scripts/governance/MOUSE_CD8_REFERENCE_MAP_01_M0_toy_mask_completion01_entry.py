"""New caller is wired exclusively to the closure01 state machine."""
from pathlib import Path
import json
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_adapter import Transport,SSHBackend,Stop
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import REMOTE,digest_file,verify_rows,save,REQUIRED
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_entry_base import bundle,seal_remote
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_transport_base import decode_collection
def require_grant(root,grant_file,runtime_freeze):
 grant=json.loads(Path(grant_file).read_text());freeze=json.loads(Path(runtime_freeze).read_text())
 assert grant['status']=='CONTROLLER_AUTHORIZED_REMOTE_RESUME' and grant['remote_root']==REMOTE
 assert grant['script_freeze_sha256']==digest_file(runtime_freeze),'GRANT_FREEZE_MISMATCH'
 verify_rows(root,freeze['scripts']);return grant
def interpret(result,requested):
 state=result['state']
 if not result['transport_ok']:return dict(result,caller_status='RETURN / TRANSPORT_FAILURE')
 if state in ('UNKNOWN','NOT_STARTED'):return dict(result,caller_status='RETURN / '+state)
 if state in ('REMOTE_ERROR','HARD_CONFLICT'):return dict(result,caller_status='RETURN / '+state)
 return dict(result,caller_status={'STARTED':'REMOTE_START_CONFIRMED','RUNNING':'REMOTE_RUNNING','EXITED_SUCCESS':'REMOTE_EXITED_AWAITING_VALIDATED_COLLECTION'}[state])
def operation(root,local_run,action,grant_file,runtime_freeze,backend=None,sleep=None):
 require_grant(root,grant_file,runtime_freeze)
 d=Path(local_run)
 b=backend if backend is not None else SSHBackend(d/'raw',grant_file)
 tr=Transport(d/'state',b,**({'sleep':sleep} if sleep is not None else {}))
 payload=bundle(root,runtime_freeze) if action=='START' else None
 return interpret(tr.request(action,payload),action)
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser()
 p.add_argument('--action',required=True,choices=['START','INSPECT_EXISTING','COLLECT'])
 for name in ('root','local-run','grant-file','runtime-freeze'):p.add_argument('--'+name,required=True)
 p.add_argument('--snapshot');p.add_argument('--local-evidence')
 a=p.parse_args();r=operation(a.root,a.local_run,a.action,a.grant_file,a.runtime_freeze)
 if a.action=='COLLECT' and r['caller_status']=='REMOTE_EXITED_AWAITING_VALIDATED_COLLECTION':
  assert a.snapshot and a.local_evidence;dest=Path(a.snapshot);dest.mkdir(exist_ok=False)
  decode_collection(r['events'],dest,[x for v in REQUIRED.values() for x in v]);seal_remote(dest,a.local_evidence,dest/'output_manifest_M0.json')
 print(json.dumps(r))
