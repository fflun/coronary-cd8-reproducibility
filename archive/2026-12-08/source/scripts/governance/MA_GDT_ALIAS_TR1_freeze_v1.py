from pathlib import Path
import csv,json,hashlib
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2];O=R/'results/MA_GDT_ALIAS_TR1_v1/run01';B='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
O.mkdir(parents=True,exist_ok=False);(O/'control').mkdir()
local=['reports/tasks/MA-GDT-ALIAS-TR1_executor_task_v1.md','scripts/atlas/MA_GDT_ALIAS_TR1_v1.R',
 'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv',
 'results/A1_TR1_IR2_v2_run03/tables/targeted_70_keys.csv','results/A1_TR1_IR2_v2_run03/tables/targeted_9_keys.csv',
 'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv','results/MA_S1_v1/run01/tables/cell_program_scores.csv',
 'results/MA_S1_v1/run01/tables/cohort_thresholds.csv','results/tables/MA-S1_mouse_programs_v1.tsv',
 'results/MA_S1_v1/run01/tables/implementation_lock.csv','scripts/atlas/ir2_v2_execute_run03.R',
 'scripts/atlas/mouse_aorta_meta_atlas_A1_TR1_IR1_execute_v1.R','STATUS.md']
entries=[]
for p in local:
    q=R/p;entries.append(dict(path=p,bytes=q.stat().st_size,sha256=sha(q),remote_path=B+'/results/MA_GDT_ALIAS_TR1_v1/run01/control/'+q.name))
remote=rows(R/'results/A1_TR1_IR2_v2_run03/tables/input_manifest.csv')
for x in remote:
    if '/results/objects/cohort_' in x['path'] and x['path'].endswith('_qc.rds'):
        entries.append(dict(path=x['path'],bytes=int(x['bytes']),sha256=x['sha256'],remote_path=x['path']))
assert len(entries)==len(local)+5
entries.append(dict(path='REMOTE_CD8',bytes=22419160,sha256='bc8be22782439ed1933e4e9cffa764058b063ba179a146b0a44cd10eabfdc179',remote_path=B+'/results/A1_TR1_IR2_v2_run03/objects/IR2_v2_CD8.rds'))
with (O/'control/input_manifest.csv').open('x',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(entries[0]));w.writeheader();w.writerows(entries)
fr=dict(task='MA-GDT-ALIAS-TR1',utc=datetime.now(timezone.utc).isoformat(),status='DESIGN_FROZEN_AUTHORIZED',inputs=entries,
 taskbook_sha256=sha(R/local[0]),script_sha256=sha(R/local[1]),control_manifest_sha256=sha(O/'control/input_manifest.csv'))
with (R/'results/tables/MA-GDT-ALIAS-TR1_task_freeze_v1.json').open('x',encoding='utf-8') as f:json.dump(fr,f,indent=2,ensure_ascii=False)
print(json.dumps(dict(task=fr['task'],taskbook_sha256=fr['taskbook_sha256'],inputs=len(entries))))
