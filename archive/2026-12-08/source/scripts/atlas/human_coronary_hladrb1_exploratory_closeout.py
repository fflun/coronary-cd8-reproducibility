"""Delivery sealing only; does not rerun statistical tests."""
import json,hashlib,csv
from pathlib import Path
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
TASK='HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01'
O=R/'results/HUMAN_CORONARY_HLADRB1_ICM_NICM_EXPLORATORY_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
done=json.loads((O/'COMPLETE.json').read_text(encoding='utf-8'))
before=json.loads((O/'input_freeze.json').read_text(encoding='utf-8'))
assert all(sha(R/x['path'])==x['sha256'] for x in before)
pf=json.loads((O/'environment_preflight.json').read_text(encoding='utf-8'))
log=R/'logs'/f'{TASK}.log'
events=[{'stage':'initial_environment_probe','result':'Bundled scipy import failed: ModuleNotFoundError; no scientific input read; reuse existing private package path'},
 {'stage':'synthetic_preflight','utc':pf['utc'],'result':'PASS','exit_code':0,'checks':9,'script_sha256':pf['script_sha256'],'plan_sha256':pf['plan_sha256']},
 {'stage':'authorized_statistics','utc':done['utc'],'result':done['status'],'exit_code':0,'checks':done['checks']},
 {'stage':'delivery_closeout','utc':datetime.now(timezone.utc).isoformat(),'protected_inputs_unchanged':len(before),'clinical_summary':done['main'],
  'project_current_before_sha256':sha(O/'PROJECT_CURRENT.before.md'),'project_current_after_sha256':sha(R/'PROJECT_CURRENT.md'),
  'note':'Administrative update authorized completion only; STATUS unchanged; no server or further calculation'}]
log.write_text('\n'.join(json.dumps(x,ensure_ascii=False,allow_nan=False) for x in events)+'\n',encoding='utf-8')
files=list(O.iterdir())+list((R/'results/tables').glob(f'{TASK}_v1_*.csv'))+[
 R/'reports'/f'{TASK}_completion_v1.md', R/'reports/tasks'/f'{TASK}_plan_v1.md',
 R/'scripts/atlas/human_coronary_hladrb1_icm_nicm_exploratory01.py',Path(__file__),log,R/'PROJECT_CURRENT.md']
out=R/'results/tables'/f'{TASK}_v1_output_manifest.csv'
rr=[{'path':p.relative_to(R).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files if p.is_file() and p!=out]
with out.open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rr)
with out.open(encoding='utf-8-sig') as f:
 for x in csv.DictReader(f):
  p=R/x['path'];assert p.stat().st_size==int(x['bytes']) and sha(p)==x['sha256']
print(f'DELIVERY VERIFIED: {len(rr)} artifacts; {len(before)} protected inputs unchanged')
