from pathlib import Path
import json,time
r=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1');o={}
for name in ['LEGACY_REFERENCE_PASS.json','LEGACY_REFERENCE_STOP.json','IDENTITY_LEGACY_REFERENCE_01_EXIT.json','PIPELINE_LEGACY_COMPLETE.json','PIPELINE_LEGACY_STOP.json','REFERENCE_CACHE_RETRY.json','PIPELINE_STOP.json','PIPELINE_COMPLETE.json','REFERENCE_CACHE.json','INSTALL.json','ENVIRONMENT_REFERENCE_PASS.json','SYNTHETIC_PREFLIGHT.json','RNA_IDENTITY_COMPLETE.json','TCR_COMPLETE.json']:
 p=r/'receipts'/name
 if p.exists():o[name]=json.loads(p.read_text())
for p in (r/'receipts').glob('*_STARTED.json'):
 x=json.loads(p.read_text());q=Path('/proc')/str(x['pid'])/'stat';state=q.read_text().split()[2]if q.exists()else'ABSENT'
 if state not in ['ABSENT','Z']:
  o[x['stage']]={'pid':x['pid'],'state':state}
  for ext in ['stdout','stderr']:
   f=r/'logs'/(x['stage']+'.'+ext)
   if f.exists():o[x['stage']][ext]=f.read_text(errors='replace')[-900:]
p=r/"logs/IDENTITY_PRIVATE_INSTALL_01.stderr"
if p.exists():o["packages_installed"]=p.read_text(errors="replace").count("* DONE (")
q=r/"public_reference_cache"
if q.exists():o["reference_cache_files"]=[{"path":str(p.relative_to(q)),"bytes":p.stat().st_size,"seconds_since_write":round(time.time()-p.stat().st_mtime,1)} for p in q.rglob("*") if p.is_file()][-20:]
q=r/'experimenthub_monaco_cache'
if q.exists():o['legacy_cache']=[{'file':p.name,'bytes':p.stat().st_size,'seconds_since_write':round(time.time()-p.stat().st_mtime,1)} for p in q.rglob('*') if p.is_file()]
print(json.dumps(o))
