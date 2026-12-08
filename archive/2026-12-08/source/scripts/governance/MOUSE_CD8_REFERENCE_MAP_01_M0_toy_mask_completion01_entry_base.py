"""Future explicitly authorized entrypoints; local tests never call SSHBackend."""
from pathlib import Path
import json,base64
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import *
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_transport_base import Transport,SSHBackend,decode_collection
def bundle(root,script_freeze):
 root=Path(root);freeze=json.loads(Path(script_freeze).read_text())
 verify_rows(root,freeze['scripts']);items=[]
 mapping={
  f'code/{PREFIX}core.py':f'scripts/governance/{PREFIX}core.py',
  f'code/{PREFIX}worker.py':f'scripts/governance/{PREFIX}worker.py',
  'code/schema.R':f'scripts/governance/{PREFIX}schema.R',
  'code/env_body.R':'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_env.R',
  'code/mask.R':'scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_mask.R',
  'sources/main.R':SOURCE_ROOT+'/R/main.R','sources/utils.R':SOURCE_ROOT+'/R/utils.R'}
 for dest,src in mapping.items():
  p=root/src;b=p.read_bytes();items.append({'path':dest,'bytes':len(b),'sha256':digest_file(p),'b64':base64.b64encode(b).decode()})
 assert next(x['sha256'] for x in items if x['path']=='sources/main.R')==MAIN_SHA
 assert next(x['sha256'] for x in items if x['path']=='sources/utils.R')==UTILS_SHA
 return {'script_freeze_sha256':digest_file(script_freeze),'files':items}
def authorized_operation(root,local_run,action,authorization,script_freeze):
 # A new Controller authorization file is required. Current local-only freeze cannot satisfy this.
 d=Path(local_run);backend=SSHBackend(d/'transport_raw',authorization);tr=Transport(d/'transport_state',backend)
 payload=bundle(root,script_freeze) if action=='START' else None
 return tr.request(action,payload)
def validate_remote_complete(snapshot):
 p=Path(snapshot);required=[x for v in REQUIRED.values() for x in v];rows=inventory(p,required)
 def j(n):return json.loads((p/n).read_text())
 for stage in ('env','schema','worker'):assert j(f'logs/{stage}_exit.json')['exit_code']==0,'NONZERO_EXIT'
 env=j('preflight/environment_receipt.json');assert env['status']=='PASS' and env['query_reads']==0 and env['reference_reads']==0
 ref=j('input/reference_file_receipt.json');assert ref['status']=='PASS' and ref['bytes']==RSIZE and ref['md5']==RMD5 and ref['source_url']==URL and ref['path']==REF and re.fullmatch('[0-9a-f]{64}',ref['sha256'])
 schema=j('tables/reference_contract.json');assert schema['status']=='PASS' and schema['reference_reads']==1 and schema['query_reads']==0
 expected={'CD8_NaiveLike','CD8_EarlyActiv','CD8_EffectorMemory','CD8_Tpex','CD8_Tex','CD4_NaiveLike','Tfh','Th1','Treg'}
 assert len(schema['factor_levels'])==9 and set(schema['factor_levels'])==expected and schema['ndim']>0
 toys=list(csv.DictReader((p/'preflight/toy_gate_checks.csv').open(encoding='utf-8-sig')))
 assert len(toys)==4 and {r['case'] for r in toys}=={'general','tie','low_support','small_query'} and all(r['status']=='PASS' for r in toys)
 q=j('input/query_file_hash_receipt.json');assert q['status']=='PASS' and q['bytes']==QSIZE and q['sha256']==QSHA and q['path']==QUERY and q['query_RDS_reads']==0
 integrity=j('input/remote_pre_post.json');assert integrity['unchanged'] and integrity['query_RDS_reads']==0
 for a,b in [('query_pre','query_post'),('reference_pre','reference_post')]:
  assert integrity[a]['sha256']==integrity[b]['sha256'] and integrity[a]['bytes']==integrity[b]['bytes']
 return rows
def seal_remote(snapshot,local_evidence,output):
 rows=validate_remote_complete(snapshot)
 local=json.loads(Path(local_evidence).read_text());assert local['status']=='LOCAL CHAIN PREPARED / AWAITING CONTROLLER REMOTE-RESUME REVIEW'
 save(output,{'status':'M0 COMPLETE / AWAITING CONTROLLER REFERENCE LOCK','root':str(snapshot),'files':rows,'self_excluded':True,'local_preparation_manifest_sha256':digest_file(local_evidence),'query_RDS_reads':0,'reference_RDS_reads':1,'M1_M4':'NOT_EXECUTED'})
if __name__=='__main__':
 import argparse
 parser=argparse.ArgumentParser(description='Future remote authorization required; not allowed under local-chain task')
 parser.add_argument('--action',choices=['START','INSPECT_EXISTING','COLLECT'],required=True)
 for field in ('root','local-run','authorization','script-freeze'):parser.add_argument('--'+field,required=True)
 parser.add_argument('--snapshot');parser.add_argument('--local-evidence')
 args=parser.parse_args()
 result=authorized_operation(args.root,args.local_run,args.action,args.authorization,args.script_freeze)
 if args.action=='COLLECT' and result.get('ok'):
  assert args.snapshot and args.local_evidence
  snap=Path(args.snapshot);snap.mkdir(exist_ok=False)
  required=[x for v in REQUIRED.values() for x in v]
  decode_collection(result['events'],snap,required)
  seal_remote(snap,args.local_evidence,snap/'output_manifest_M0.json')
 print(json.dumps(result))
