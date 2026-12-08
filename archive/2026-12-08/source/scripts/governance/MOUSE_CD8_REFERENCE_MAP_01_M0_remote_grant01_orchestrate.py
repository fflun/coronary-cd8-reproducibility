"""Grant-bound orchestration only; frozen14 runtime implementation unchanged."""
from pathlib import Path
import sys,json,time,traceback
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core import save,digest_file,verify_rows,REQUIRED
from MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_entry import operation,seal_remote,decode_collection
from MOUSE_CD8_REFERENCE_MAP_01_M0_transport_closure01_adapter import events
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01';D=BASE/'m0_ir1_v2_remote'
GRANT=ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_M0_remote_resume_grant_v1.json'
FREEZE=BASE/'m0_transport_closure01/runtime_freeze_pre.json';LOCAL=BASE/'m0_local_R_resume01/output_manifest_local_R_resume01.json'
def integrity(stage):
 assert digest_file(GRANT)=='87ce55209414a87c46b82191fdb909e8220bd7bcb50330e41ee6eeae566cda81'
 assert digest_file(FREEZE)=='273382df2546c6d38b4e16ce1f62227bab51e61b51668abb7cf0b988e77717b8'
 assert digest_file(LOCAL)=='c7f5147fe625641f6746eca9ef5e44340cdf0792e442665a17386010012beba3'
 original=json.loads((ROOT/'results/tables/MOUSE-CD8-REFERENCE-MAP-01_authorization_freeze_v1.json').read_text())['inputs'];verify_rows(ROOT,original)
 runtime=json.loads(FREEZE.read_text())['scripts'];verify_rows(ROOT,runtime)
 save(D/f'integrity_{stage}.json',{'original36':original,'runtime14':runtime,'all_unchanged':True,'grant_sha256':digest_file(GRANT),'local_evidence_sha256':digest_file(LOCAL)})
def latest_partial(tag):
 records=sorted((D/'transport/state').glob('*/*attempt*.json'),key=lambda p:p.stat().st_mtime_ns)
 if not records:return None
 x=json.loads(records[-1].read_text());ev=events(x.get('raw',{}).get('stdout',''))
 if not any(e.get('event')=='FILE' for e in ev):return None
 dest=D/'snapshots'/tag;dest.mkdir(parents=True,exist_ok=False)
 decode_collection(ev,dest,[]);return dest
def main(action):
 if action=='START':
  D.mkdir(exist_ok=False)
  save(D/'orchestrator_freeze.json',{'path':str(Path(__file__).relative_to(ROOT)).replace('\\','/'),'sha256':digest_file(__file__),'scope':'only frozen entry orchestration and packaging'})
  integrity('pre')
 tag=str(time.time_ns())
 try:
  result=operation(ROOT,D/'transport',action,GRANT,FREEZE)
  if action=='COLLECT':
   dest=D/'snapshots'/tag;dest.mkdir(parents=True,exist_ok=False);decode_collection(result['events'],dest,[])
   if result['caller_status']=='REMOTE_EXITED_AWAITING_VALIDATED_COLLECTION':
    seal_remote(dest,LOCAL,dest/'output_manifest_M0.json');result['validated_snapshot']=str(dest)
   result['snapshot']=str(dest)
  compact={k:v for k,v in result.items() if k not in ('events',)};save(D/f'operation_{tag}.json',compact);print(json.dumps(compact),flush=True)
 except Exception as e:
  partial=latest_partial(tag)
  save(D/f'operation_error_{tag}.json',{'action':action,'error':repr(e),'partial_snapshot':str(partial) if partial else None,'traceback':traceback.format_exc()})
  print(json.dumps({'status':'RETURN','error':repr(e),'partial_snapshot':str(partial) if partial else None}),flush=True);raise
if __name__=='__main__':main(sys.argv[1])
