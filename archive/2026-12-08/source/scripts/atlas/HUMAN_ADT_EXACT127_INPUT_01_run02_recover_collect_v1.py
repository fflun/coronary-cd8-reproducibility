"""Bounded one-status/conditional-one-collect recovery; no launch or RDS read."""
import sys,json,datetime
from pathlib import Path
sys.dont_write_bytecode=True
import HUMAN_ADT_EXACT127_INPUT_01_run02_driver_v1 as d
t=d.t
ADD=Path('reports/tasks/HUMAN-ADT-EXACT127-INPUT-01_run02_collection_recovery_v1.md')
def status():
 assert t.fp(ADD)['sha256']=='2b6afa49138dd8e4a816331be2ed0f645fd76bacb29bd9f9670f138d0dcac19e'
 hold=t.OUT/'logs/transport_hold_manifest.json'
 records=json.loads(hold.read_text(encoding='utf-8'))['required_artifacts']
 for a in records:assert t.fp(a['path'])==a,a['path']
 for a in json.loads((t.OUT/'inputs/input_pre.json').read_text(encoding='utf-8')):assert t.fp(a['path'])==a
 old=json.loads((t.OUT/'logs/status02_receipt.json').read_text())
 elapsed=(datetime.datetime.now(datetime.timezone.utc)-datetime.datetime.fromisoformat(old['end'])).total_seconds()
 assert elapsed>=120,'120-second interval required; no automatic retry'
 t.save(t.OUT/'logs/collection_recovery_preservation_pre_v1.json',dict(addendum=t.fp(ADD),old_hold_manifest=t.fp(hold),preserved_records=records,old55_unchanged=True,status02_elapsed_seconds=elapsed,status02_ssh_exit_code=old['exit_code'],known_outer_python_exit_code=1))
 code='RUN='+repr(t.REMOTE)+'\n'+r'''
import pathlib,json,os
r=pathlib.Path(RUN);result={}
for n in ['launch_receipt.json','read_started.json','read_finished.json','R_error.json','extraction_complete.json','exit_receipt.json','supervisor_done.json','source_live_post.json']:
 p=r/'logs'/n
 if p.exists():result[n]=json.loads(p.read_text())
assert result['launch_receipt.json']['pid']==662970 and result['launch_receipt.json']['supervisor_pid']==662968,'JOB_IDENTITY_CONFLICT'
proc={}
for pid in (662968,662970):
 path=pathlib.Path('/proc')/str(pid);item=dict(exists=path.exists())
 if path.exists():
  cmd=(path/'cmdline').read_bytes().replace(b'\0',b' ').decode(errors='replace')
  item['matches_expected_job']=str(r) in cmd
  item['status']=[x for x in (path/'status').read_text().splitlines() if x.startswith(('Name:','State:','VmRSS:'))]
 proc[str(pid)]=item
result['process_state']=proc
result['files']=[dict(path=str(p.relative_to(r)),bytes=p.stat().st_size) for p in sorted(r.rglob('*')) if p.is_file()]
done=result.get('supervisor_done.json');exitrec=result.get('exit_receipt.json')
result['collect_allowed']=bool(done and exitrec and exitrec.get('pid')==662970 and (r/'logs/remote_manifest.json').exists() and not proc['662970'].get('matches_expected_job',False))
print(json.dumps(result))
'''
 result=d.request(code,'collection_recovery_status01')
 t.save(t.OUT/'logs/collection_recovery_status_v1.json',result)
 print(json.dumps({k:v for k,v in result.items() if k!='files'}))
def collect():
 result=json.loads((t.OUT/'logs/collection_recovery_status_v1.json').read_text())
 assert result['collect_allowed'],'Not closed or identity conflict: no collect'
 assert not (t.OUT/'remote_evidence').exists()
 d.collect()
if __name__=='__main__':
 if sys.argv[1]=='status':status()
 elif sys.argv[1]=='collect':collect()
