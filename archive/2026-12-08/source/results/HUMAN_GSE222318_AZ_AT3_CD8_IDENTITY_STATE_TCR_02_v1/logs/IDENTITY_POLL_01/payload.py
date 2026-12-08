from pathlib import Path
import json
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1')
out={}
for directory in ['receipts','logs','preflight']:
 for p in (root/directory).iterdir():
  if p.is_file() and p.suffix in ['.json','.csv','.stdout','.stderr']:
   out[str(p.relative_to(root))]=p.read_text(errors='replace')[-10000:]
print(json.dumps(out))
