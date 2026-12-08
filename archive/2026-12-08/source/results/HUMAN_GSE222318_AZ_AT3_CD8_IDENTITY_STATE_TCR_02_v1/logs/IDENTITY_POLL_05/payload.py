from pathlib import Path
import json,subprocess
root=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1')
out={}
for p in (root/'receipts').glob('*.json'):out[str(p.relative_to(root))]=p.read_text()
for p in (root/'logs').glob('*'):out[str(p.relative_to(root))]=p.read_text(errors='replace')[-1600:]
print(json.dumps(out))
