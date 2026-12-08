"""Seal already-computed artifacts; no scientific calculations."""
import csv,hashlib,json,shutil
from datetime import datetime,timezone
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_GSE314596_ICM_NICM_STATE_COMPARISON_01_v1'
RUN=BASE/'run01'
TASK='HUMAN-GSE314596-ICM-NICM-STATE-COMPARISON-01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
assert not (RUN/'completion_seal.json').exists(), 'Already sealed, do not reseal'
complete=json.loads((RUN/'receipts/numeric_complete.json').read_text())
qa=json.loads((RUN/'receipts/independent_arithmetic_QA.json').read_text())
assert complete['inputs_unchanged']==20 and qa['status']=='PASS'
assert all(r['passed'] for r in qa['checks'])
assert (ROOT/'STATUS.md').read_bytes()==(RUN/'receipts/STATUS.md.before').read_bytes()
for r in csv.DictReader((RUN/'tables/input_pre_post.csv').open(encoding='utf-8-sig')):
    assert sha(ROOT/r['path'])==r['pre_sha256']==r['post_sha256']
figs=list((RUN/'figures').glob('*.png')); assert len(figs)==3
write(RUN/'receipts/visual_QA.json',{'status':'PASS','reviewer':'Controller visual inspection in current turn',
    'figures':[p.name for p in figs],'checked':'all three figures opened; labels/counts/colors/NA and non-CI range visible; no clipping identified',
    'limitations':'static export review, no interactive/mobile surface','version':'v1'})
write(RUN/'receipts/technical_repairs.json',{'repairs':[
    'Bundled runtime imports failed before data: reuse existing Python312; no installation or scientific algorithm change',
    'Initial M0 correctly failed because original reviewed numeric scrublet column had only159 values; accepted overlay explicitly bound before outcomes',
    'Overlay comparison initially included other2993 cohorts historical high FALSE-to-NA correction; GSE314596 high flags unchanged; restrict cutoff equivalence check to actual cohort',
    'Preflight scipy field NOT_REQUIRED_NOT_INSTALLED describes absent bundled dependency; SciPy was not used or probed in final Python312. Actual used packages and executable were verified'],
    'successful_scientific_execution_count':1,'source_outputs_replaced':False,'failure_records_preserved':True})
shutil.copy2(ROOT/'PROJECT_CURRENT.md',RUN/'receipts/PROJECT_CURRENT.md.after')
report=ROOT/'reports'/f'{TASK}_executor_evidence_v1.md'; assert report.exists()
write(RUN/'receipts/completion.json',{'task':TASK,'status':'DESCRIPTIVE_COMPLETE_WITH_LIMITATIONS','utc':datetime.now(timezone.utc).isoformat(),
    'tables':27,'figures':3,'scientific_input_hashes_unchanged':20,'original_frozen_input_count':19,
    'explicit_accepted_score_overlay_count':1,'patient_inference_authorized':False,'P_values_computed':False,
    'frozen_membership':{'CD8':16323,'candidate':127,'supporting':473},'server_contact':False,'expression_read':False,
    'script_sha256':sha(ROOT/'scripts/atlas/31_gse314596_icm_nicm_descriptive_v1.py'),
    'independent_QA':'stdlib arithmetic verification, not independent biological replication',
    'STATUS_unchanged':True,'PROJECT_CURRENT':'administrative update; before and after snapshots preserved','next_analysis_authorized':False})
with (RUN/'logs/execution.jsonl').open('a',encoding='utf-8') as f:
    f.write(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),'event':'DELIVERY_CLOSED','status':'DESCRIPTIVE_COMPLETE_WITH_LIMITATIONS','new_downstream_started':False})+'\n')
shutil.copy2(RUN/'logs/execution.jsonl',RUN/'logs/execution.jsonl.sealed')
artifacts=sorted(p for p in RUN.rglob('*') if p.is_file())
artifacts += [report,ROOT/'scripts/atlas/31_gse314596_icm_nicm_descriptive_v1.py',
    ROOT/'scripts/governance/verify_gse314596_icm_nicm_v1.py',Path(__file__).resolve(),
    BASE/'environment_preflight_v1.json',BASE/'environment_preflight_failure_01.md']
manifest=[]
for p in artifacts:
    item={'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)}
    if p.suffix=='.csv':
        with p.open(encoding='utf-8-sig',newline='') as f:
            rd=csv.reader(f); item['columns']=next(rd); item['rows']=sum(1 for _ in rd)
    manifest.append(item)
mp=RUN/'output_manifest.json'; write(mp,{'task':TASK,'status':'DESCRIPTIVE_COMPLETE_WITH_LIMITATIONS','artifacts':manifest,
    'note':'manifest and completion_seal excluded from own artifact list to avoid circular hashes; dynamic PROJECT_CURRENT represented by after snapshot'})
for r in manifest:assert sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes']
write(RUN/'completion_seal.json',{'utc':datetime.now(timezone.utc).isoformat(),'manifest_sha256':sha(mp),'artifacts_verified':len(manifest),
    'status':'DESCRIPTIVE_COMPLETE_WITH_LIMITATIONS','report':report.relative_to(ROOT).as_posix(),'report_sha256':sha(report)})
print('SEALED',len(manifest),'artifacts',sha(mp))
