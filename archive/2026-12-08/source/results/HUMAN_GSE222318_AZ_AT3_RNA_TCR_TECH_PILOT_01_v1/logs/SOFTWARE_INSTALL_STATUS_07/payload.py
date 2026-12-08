from pathlib import Path
import json,os
p=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_RNA_TCR_TECH_PILOT_01_v1/run01/software')
r={}
for name in ['INSTALL_LAUNCH.json','preflight/INSTALL_RECEIPT.json']:
 f=p/name
 if f.exists():r[name]=json.loads(f.read_text())
for name in ['preflight/version.stdout','preflight/version.stderr','preflight/vdj_help.stdout','preflight/vdj_help.stderr','preflight/synthetic_interfaces.stdout','preflight/synthetic_interfaces.stderr','install_worker.stderr']:
 f=p/name
 if f.exists():r[name]=f.read_text()[-20000:]
print(json.dumps(r))
