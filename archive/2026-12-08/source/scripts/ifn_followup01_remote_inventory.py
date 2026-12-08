"""One task-scoped read-only inventory; reuse authorized SSH transport/retry rules."""
from pathlib import Path
import sys,json
ROOT=Path(__file__).resolve().parents[1]
W=ROOT/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=W
payload=r'''
from pathlib import Path
import json
base=Path('/home/data/t130627/coronary_Tcell/atlas/results')
roots=[base/'HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01',base/'HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01']
out=[]
for root in roots:
 files=[]
 for p in root.rglob('*'):
  if not p.is_file():continue
  n=p.name.lower()
  if p.suffix.lower() in ['.rds','.rdata','.rda'] or any(x in n for x in ['fit','model','rank','effect','param','receipt']):
   files.append(dict(path=str(p),bytes=p.stat().st_size))
 out.append(dict(root=str(root),exists=root.exists(),files=files))
print(json.dumps(dict(mode='READ_ONLY_PATH_AND_SIZE_ONLY',analyses=out)))
'''
(W/'code/remote_inventory_payload.py').write_text(payload,encoding='utf-8')
raw=t.request('ssh01_original_fit_inventory',payload)
(W/'receipts/remote_fit_inventory.json').write_text(raw,encoding='utf-8')
z=json.loads(raw)
for a in z['analyses']:
 print(a['root'], 'exists',a['exists'],'candidate_files',len(a['files']))
 print(json.dumps([x for x in a['files'] if Path(x['path']).suffix.lower() in ['.rds','.rdata','.rda']],indent=2))
