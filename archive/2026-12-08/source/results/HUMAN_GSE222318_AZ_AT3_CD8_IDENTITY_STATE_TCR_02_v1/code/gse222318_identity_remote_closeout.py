from pathlib import Path
import hashlib,json,datetime
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1')
files=[]
for d in ['objects','sources','code']:
 for p in (root/d).rglob('*'):
  if p.is_file():files.append({'path':str(p.relative_to(root)),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
procs=[]
for p in (root/'receipts').glob('*_STARTED.json'):
 r=json.loads(p.read_text());pid=r['pid'];stat=Path('/proc')/str(pid)/'stat';state=stat.read_text().split()[2] if stat.exists() else 'ABSENT';procs.append({'stage':r['stage'],'pid':pid,'state':state})
result={'status':'PASS','time_UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'files':files,'processes':procs}
(root/'receipts/REMOTE_ARTIFACT_MANIFEST.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result))
