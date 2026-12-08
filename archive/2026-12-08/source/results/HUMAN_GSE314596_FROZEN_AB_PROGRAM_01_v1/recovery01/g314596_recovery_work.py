import sys,json,base64,hashlib,shutil
from pathlib import Path
import pandas as pd
from g314596_control import ROOT,RUN,REMOTE,t,put,sha
REC=RUN/'recovery01';t.RUN=REC;t.REMOTE=REMOTE
assert json.loads((REC/'receipt.json').read_text(encoding='utf-8'))['exit']==0
def launch():
 d=pd.read_csv(RUN/'tables/cell_clinical_overlay.csv',low_memory=False)
 p=pd.read_csv(ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1.csv');p=p[p.dataset=='GSE314596']
 assert set(p.barcode)==set(d.cell_key)
 d=d.merge(p[['barcode','cd8_partition_reviewed_v1','cd8_broad_annotation_reviewed_v1']],left_on='cell_key',right_on='barcode',validate='one_to_one')
 assert (d.cd8_only_cluster==d.cd8_partition_reviewed_v1).all()
 d[['cell_key','sampleID','patient_unit','nCount_RNA','nFeature_RNA','cd8_partition_reviewed_v1','cd8_broad_annotation_reviewed_v1']].to_csv(REC/'cells_input.csv',index=False)
 files=[(REC/'cells_input.csv','cells_input.csv'),(RUN/'inputs/rule_spec.json','rule_spec.json'),(Path(__file__).resolve().parent/'g314596_input_export.R','g314596_input_export.R')]
 rows=[dict(name=n,data=base64.b64encode(p.read_bytes()).decode(),sha256=sha(p)) for p,n in files]
 payload='root='+repr(REMOTE)+'\nrows='+repr(rows)+'\n'+r'''
import os,json,subprocess,base64,hashlib,time
from pathlib import Path
r=Path(root);assert not r.exists(),'Existing remote run: inspect before any launch'
r.mkdir(parents=True);w=r/'input_export';w.mkdir()
for x in rows:
 b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];(w/x['name']).write_bytes(b)
s=w/'supervisor.py';s.write_text("import os,subprocess,json,time\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\ne=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',R_LIBS_USER='/home/data/t130627/R_libs')\nwith (w/'run.stdout').open('xb') as o,(w/'run.stderr').open('xb') as er:\n p=subprocess.Popen(['/usr/local/bin/Rscript','--vanilla',str(w/'g314596_input_export.R'),str(w)],cwd=w,env=e,stdout=o,stderr=er)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid,start=time.time())))\n rc=p.wait()\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time())))\n")
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=er,start_new_session=True,cwd=w)
print(json.dumps(dict(status='INPUT_EXPORT_LAUNCHED',supervisor_pid=p.pid,path=str(w),workers=1,internal_threads=1,DE_started=False)))
'''
 z=json.loads(t.request('ssh02_input_export_launch',payload));put(REC/'input_export_launch.json',z);print(json.dumps(z))
def collect():
 payload='root='+repr(REMOTE)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
w=Path(root)/'input_export';out=dict(exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None,stdout=(w/'run.stdout').read_text()[-3000:] if (w/'run.stdout').exists() else '',stderr=(w/'run.stderr').read_text()[-5000:] if (w/'run.stderr').exists() else '',files=[])
if out['exit'] is not None:
 for p in w.iterdir():
  if p.is_file() and p.suffix!='.rds':
   b=p.read_bytes();out['files'].append(dict(path=p.name,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(out))
'''
 label=sys.argv[2] if len(sys.argv)>2 else 'ssh03_input_export_collect'
 z=json.loads(t.request(label,payload));files=z.pop('files');dest=REC/'input_export';dest.mkdir(exist_ok=True)
 for x in files:
  b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=dest/x['path']
  if p.exists():assert p.read_bytes()==b
  else:p.write_bytes(b)
 put(REC/(label+'.json'),z);print(json.dumps(z,ensure_ascii=False));print('FILES',len(files))
def launch_full():
 script=Path(__file__).resolve().parent/'g314596_full_input_export.R'
 payload='root='+repr(REMOTE)+'\ndata='+repr(base64.b64encode(script.read_bytes()).decode())+'\nexpected='+repr(sha(script))+'\n'+r'''
import os,json,subprocess,base64,hashlib,shutil
from pathlib import Path
r=Path(root);old=r/'input_export';assert json.loads((old/'exit.json').read_text())['exit']==1
assert 'all(umi == cells$nCount_RNA)' in (old/'run.stderr').read_text()
assert json.loads((old/'environment_receipt.json').read_text())['status']=='PASS'
source=Path('/home/data/t130627/coronary_Tcell/atlas/objects/GSE314596_slim.rds');assert source.is_file() and source.stat().st_size==1590015432
avail=int(next(x.split()[1] for x in Path('/proc/meminfo').read_text().splitlines() if x.startswith('MemAvailable:')));assert avail>16*1024*1024
w=r/'full_input_export_v2';assert not w.exists();w.mkdir()
for n in ['cells_input.csv','rule_spec.json','environment_receipt.json']:shutil.copy2(old/n,w/n)
b=base64.b64decode(data);assert hashlib.sha256(b).hexdigest()==expected;(w/'g314596_full_input_export.R').write_bytes(b)
s=w/'supervisor.py';s.write_text((old/'supervisor.py').read_text().replace('g314596_input_export.R','g314596_full_input_export.R'))
with (w/'supervisor.stdout').open('xb') as o,(w/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(s)],stdout=o,stderr=er,start_new_session=True,cwd=w)
print(json.dumps(dict(status='FULL_INPUT_EXPORT_LAUNCHED',supervisor_pid=p.pid,path=str(w),workers=1,internal_threads=1,available_KiB=avail,DE_started=False)))
'''
 z=json.loads(t.request('ssh06_full_input_export_v2_launch',payload));put(REC/'full_input_export_v2_launch.json',z);print(json.dumps(z))
def collect_full():
 # Same collector, isolated full-feature export directory; no large RDS transfer.
 payload='root='+repr(REMOTE)+'\n'+r'''
import json,base64,hashlib
from pathlib import Path
w=Path(root)/'full_input_export_v2';out=dict(exit=json.loads((w/'exit.json').read_text()) if (w/'exit.json').exists() else None,stdout=(w/'run.stdout').read_text()[-2000:] if (w/'run.stdout').exists() else '',stderr=(w/'run.stderr').read_text()[-3000:] if (w/'run.stderr').exists() else '',files=[])
if out['exit'] is not None:
 for p in w.iterdir():
  if p.is_file() and p.suffix!='.rds':
   b=p.read_bytes();out['files'].append(dict(path=p.name,data=base64.b64encode(b).decode(),sha256=hashlib.sha256(b).hexdigest()))
print(json.dumps(out))
'''
 label=sys.argv[2] if len(sys.argv)>2 else 'ssh07_full_input_export_v2_collect'
 z=json.loads(t.request(label,payload));files=z.pop('files');dest=REC/'full_input_export_v2';dest.mkdir(exist_ok=True)
 for x in files:
  b=base64.b64decode(x['data']);assert hashlib.sha256(b).hexdigest()==x['sha256'];p=dest/x['path']
  if p.exists():assert p.read_bytes()==b
  else:p.write_bytes(b)
 put(REC/(label+'.json'),z);print(json.dumps(z,ensure_ascii=False));print('FILES',len(files))
if __name__=='__main__':globals()[sys.argv[1]]()
