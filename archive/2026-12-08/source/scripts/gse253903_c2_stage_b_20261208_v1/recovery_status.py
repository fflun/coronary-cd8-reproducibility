from bootstrap import *
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as t
t.RUN=RUN
payload=r'''from pathlib import Path
import json,subprocess,zipfile
d=Path('/home/data/t130627/coronary_Tcell/atlas/results/GSE253903_C2_STAGE_B_20261208_v1/run01/input_recovery/attempt02')
p=d/'recovery_receipt.json';r=dict(receipt_exists=p.exists())
if p.exists():r['receipt']=json.loads(p.read_text())
q=d/'frozen_core_original_features.zip';r['zip_bytes']=q.stat().st_size if q.exists() else None
try:
 with zipfile.ZipFile(q) as z:r['zip_members']=z.namelist()
except Exception as e:r['zip_error']=type(e).__name__
r['recovery_processes']=[x for x in subprocess.check_output(['ps','-u','t130627','-o','pid=,args='],text=True).splitlines() if 'python3 -' in x and 'sshd' not in x]
print(json.dumps(r))
'''
r=json.loads(t.request('ssh04_recovery_status_only',payload));dump(RUN/'recovery_status_after_timeout.json',r);print(json.dumps(r))
