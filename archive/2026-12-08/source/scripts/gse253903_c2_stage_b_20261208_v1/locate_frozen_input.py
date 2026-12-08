from bootstrap import *
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as transport
transport.RUN=RUN
payload=r'''import json,hashlib
from pathlib import Path
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01')
ps=[root/'input/GSE253903_RAW.tar.manual_attempt1.uploading',root/'input/GSE253903_RAW.tar']
r=[]
for p in ps:
 d=dict(path=str(p),exists=p.exists())
 if p.exists():
  d['bytes']=p.stat().st_size
  with p.open('rb') as f:d['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
 r.append(d)
print(json.dumps(dict(candidates=r,triples_complete=sum((root/'input/GSE253903'/x).exists() for x in ['GSM8029962_RPE007_matrix.mtx.gz']))))
'''
r=json.loads(transport.request('ssh01_frozen_input_location',payload));dump(RUN/'frozen_remote_input_location.json',r);print(json.dumps(r))
