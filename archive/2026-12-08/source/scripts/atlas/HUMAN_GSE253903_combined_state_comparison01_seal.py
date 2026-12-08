"""Close completed bounded run: receipts, static QA note, manifest. No scientific computation."""
from pathlib import Path
import csv,json,hashlib,shutil
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]; TASK='HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01'
RUN=ROOT/'results/HUMAN_GSE253903_COMBINED_STATE_COMPARISON_01_v1/run01'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def js(p,x):
    if p.exists():raise FileExistsError(p)
    p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
if (RUN/'completion_receipt.json').exists():raise RuntimeError('Already sealed; do not repeat')
freeze=json.loads((ROOT/'reports/tasks'/f'{TASK}_freeze_v1.json').read_text(encoding='utf-8'))
for a in freeze['artifacts']:
    p=ROOT/a['path'];assert p.stat().st_size==a['bytes'] and sha(p)==a['sha256'],p
assert sha(ROOT/'STATUS.md')==sha(RUN/'pre_STATUS.md')
for file,expected in [('numeric_checks',463),('delivery_numeric_checks',232)]:
    with (ROOT/'results/tables'/f'{TASK}_{file}.csv').open(encoding='utf-8') as f: r=list(csv.DictReader(f))
    assert len(r)==expected and all(x['passed']=='True' for x in r)
env=json.loads((RUN/'environment_receipt.json').read_text(encoding='utf-8'))
assert all(x['passed'] for x in env['checks'])
assert env['script_sha256']==sha(ROOT/'scripts/atlas/HUMAN_GSE253903_combined_state_comparison01.py')
js(RUN/'visual_QA.json',dict(status='PNG_VISUAL_QA_PASS',reviewed=['01_patient_differences.png','02_combination_depth_v1a.png'],observed='Axes, labels, patient counts, missing versus zero and plotted directions inspected; no clipping observed. PDF uses same plotting exports; no separate PDF render claimed.',superseded='02_combination_depth.png/pdf retained; v1a adds depth N and common x scale',science_changed=False))
shutil.copy2(ROOT/'PROJECT_CURRENT.md',RUN/'post_PROJECT_CURRENT.md')
rec=dict(at=datetime.now(timezone.utc).isoformat(),status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',scientific_interpretation_proposed='PARTIAL_CROSS_STUDY_STATE_SUPPORT',frozen_artifacts_unchanged=19,environment_checks=len(env['checks']),numeric_checks=463,readback_checks=232,main_numeric_runs=1,formal_figures=2,STATUS_unchanged=True,downstream_started=False)
js(RUN/'completion_receipt.json',rec)
with (RUN/'execution.log').open('a',encoding='utf-8') as f:f.write(rec['at']+' COMPLETE; stop for Controller review. No downstream started.\n')
shutil.copy2(RUN/'execution.log',RUN/'execution.log.sealed')
files=list(RUN.rglob('*'))
files += list((ROOT/'results/tables').glob(TASK+'_*.csv'))
files += list((ROOT/'results/figures').glob(TASK+'_*.png'))+list((ROOT/'results/figures').glob(TASK+'_*.pdf'))
files += [ROOT/'reports'/f'{TASK}_executor_evidence.md']
files += list((ROOT/'scripts/atlas').glob('HUMAN_GSE253903_combined_state_comparison01*.py'))
entries=[]
for p in sorted(set(files)):
    if not p.is_file():continue
    if 'output_manifest' in p.name:continue
    role='FORMAL_OUTPUT'
    if p.name.endswith('_02_combination_depth.png') or p.name.endswith('_02_combination_depth.pdf'):role='SUPERSEDED_VISUAL_PRESERVED'
    if p.name.endswith('_direction_stability.csv'):role='RAW_STATUS_PRESERVED_USE_REVIEWED'
    if p.name.startswith('pre_') or p.name.startswith('post_'):role='ADMINISTRATIVE_SNAPSHOT'
    rows=None
    if p.suffix=='.csv':
        with p.open(encoding='utf-8-sig',newline='') as f:rows=max(sum(1 for _ in csv.reader(f))-1,0)
    entries.append(dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p),rows=rows,role=role))
out=ROOT/'results/tables'/f'{TASK}_output_manifest.csv'
if out.exists():raise FileExistsError(out)
with out.open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(entries[0]));w.writeheader();w.writerows(entries)
for a in entries:assert (ROOT/a['path']).stat().st_size==a['bytes'] and sha(ROOT/a['path'])==a['sha256']
js(RUN/'output_manifest_check.json',dict(status='PASS',artifacts=len(entries),manifest_sha256=sha(out),self_and_manifest_check_excluded=True,log_sealed_equal=sha(RUN/'execution.log')==sha(RUN/'execution.log.sealed')))
print(json.dumps(rec));print('manifest_verified',len(entries),'table_rows_in_manifest',sum(a['rows'] is not None for a in entries))
