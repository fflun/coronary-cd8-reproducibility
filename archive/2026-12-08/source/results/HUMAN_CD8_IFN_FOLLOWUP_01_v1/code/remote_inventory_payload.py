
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
