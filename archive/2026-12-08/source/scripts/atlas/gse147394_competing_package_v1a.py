"""Seal completed evidence only; no numerical analysis or model invocation."""
import csv, json, hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01'
RUN=ROOT/'results/HUMAN_GSE253903_GSE147394_NONDEFINITION_COMPETING_COMPARISON_01_v1a/run01'
TD=RUN/'tables'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def rd(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wc(p,rows):
 with p.open('w',encoding='utf-8',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def now():return datetime.now(timezone.utc).isoformat()
assert not (RUN/'completion_receipt.json').exists(),'Already sealed; do not overwrite a completed package'
num=json.loads((RUN/'numeric_complete.json').read_text(encoding='utf-8'))
qa=json.loads((RUN/'independent_numeric_QA.json').read_text(encoding='utf-8'))
assert num['status']=='NUMERIC_STAGES_COMPLETE' and qa['status']=='PASS'
pre=json.loads((RUN/'inputs_pre.json').read_text(encoding='utf-8'))
assert all(sha(ROOT/r['path'])==r['sha256'] for r in pre)
for stage in ('analysis','figure'):assert json.loads((RUN/f'{stage}.exit.json').read_text(encoding='utf-8'))['exit_code']==0
put(RUN/'engineering_fixes.json',[
 dict(stage='environment_install',issue='Inherited LC variables/native encoding prevented local Windows zip install in Chinese path',fix='Removed inherited LANG/LANGUAGE/LC_* for task R subprocess; native ucrt UTF-8 locale; reran installation only',science_changed=False,evidence='environment_install.stderr; environment_install.attempt02.exit.json'),
 dict(stage='M0_synthetic',issue='Exact floating-point comparison rho == -1 failed from rounding',fix='Synthetic assertion uses abs(rho+1)<1e-12; no scientific gate changed',science_changed=False,evidence='M0.stderr; M0.attempt02.exit.json'),
 dict(stage='QA',issue='Optional scipy unavailable; Windows default GBK could not decode UTF-8 receipt',fix='Independent standard-library rank correlation; explicit UTF-8 receipt read; QA only resumed',science_changed=False,evidence='independent_numeric_QA.json; terminal errors retained in conversation; final check script'),
 dict(stage='R_runtime',issue='Official edgeR calcNormFactors rename notice',fix='Retained official calcNormFactors TMM call; notice is not an analysis failure',science_changed=False,evidence='analysis.stderr')])
wc(TD/'evidence_dimensions.csv',[
 dict(dimension='reference_information',status='COMPUTABLE_DIRECTIONALLY_COHERENT',evidence='Primary reference axes 5/5 donor-vs-others rho positive; no classifier accuracy claim'),
 dict(dimension='query_association',status=num['grade'],evidence='Two primary rho -0.341/-0.382; 5/5 reference donors and 5/6 query patients negative; frozen sensitivities same sign'),
 dict(dimension='increment_beyond_TEM_axis',status='NO_CLEAR_TPEX_SPECIFIC_ADVANTAGE',evidence='Same3 Delta rho 0.012; direct TPEX-TEM rho 0.040; donor/patient mixed Delta signs'),
 dict(dimension='naive_and_short_activation',status='NOT_EVALUATED',evidence='No directly sorted controls in this input'),
 dict(dimension='target_identity_upgrade',status='NOT_SUPPORTED',evidence='Group contrast only; no cell mapping; no matched protein or functional assay')])
wc(TD/'competing_explanations.csv',[
 dict(explanation='ordinary_early_memory_side',support='Inverse TPEX/TCM and TEM/TCM rank associations',against_or_limit='No absolute state positioning; U is unclassified',status='DIRECTION_COMPATIBLE_NOT_IDENTITY'),
 dict(explanation='stem_or_TSCM',support='Weak positive TSCM-TCM rho 0.113',against_or_limit='No self-renewal or differentiation evidence',status='NOT_ESTABLISHED'),
 dict(explanation='author_TPEX_axis',support='Reference internally coherent',against_or_limit='Two primary query associations negative',status='NO_ADDED_TPEX_SUPPORT_NOT_GLOBAL_EXCLUSION'),
 dict(explanation='general_early_memory_effector_axis',support='TEM-TCM association also negative',against_or_limit='Cannot isolate tissue or activation effects',status='NOT_EXCLUDED'),
 dict(explanation='pure_naive_or_transient_activation',support='NA',against_or_limit='No directly corresponding reference',status='NOT_EVALUATED')])
put(RUN/'figure_visual_QA.json',dict(utc=now(),status='PASS',method='Controller visually inspected emitted 3600x2500 PNG; PDF generated from same base-R renderer',checks=['All five axes visible','Negative signs and zero lines correct','Counts/donor scope included','Full and no-RPL/RPS/MT shown','No clipping or text overlaps observed'],limitations=['No separate PDF raster rendering','No formal colour-blindness simulator; shape/fill/position and table also encode comparison']))
report=ROOT/'reports'/f'{TASK}_executor_evidence_v1a.md';assert report.exists()
put(RUN/'administrative_updates.json',dict(scientific_inputs_unchanged=True,files=[dict(path=p,before_sha256=sha(RUN/(p+'.before')),after_sha256=sha(ROOT/p),role='Administrative point-in-time update, not frozen scientific input') for p in ('PROJECT_CURRENT.md','STATUS.md')]))
put(RUN/'completion_receipt.json',dict(utc=now(),task=TASK,status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED',science_description=num['grade'],protected_inputs=22,independent_implementation_checks=qa['checks'],actual_scientific_runs=1,server_connections=0,query_DE_refits=0,mapping=False,candidate_selection=False,downstream_started=False,report=report.relative_to(ROOT).as_posix(),figure_visual_QA='PASS',external_independent_controller_acceptance='NOT_YET_PERFORMED'))
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(utc=now(),stage='PACKAGE_CLOSEOUT',status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',inputs_same=22,checks=qa['checks'],scientific_runs=1,stopped=True))+'\n')
(RUN/'execution.jsonl.sealed').write_bytes((RUN/'execution.jsonl').read_bytes())
# Exclude cached binaries/private library and the manifest's own circular hash.
files=list(p for p in RUN.iterdir() if p.is_file())+list(TD.glob('*.csv'))
files += [report]+list((ROOT/'results/figures').glob(TASK+'_summary_v1a.*'))+list((ROOT/'scripts/atlas').glob('gse147394_competing*.*'))
rows=[]
for p in sorted(set(files)):
 row=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p),data_rows=len(rd(p)) if p.suffix=='.csv' else 'NA')
 rows.append(row)
wc(RUN/'output_manifest.csv',rows)
wc(ROOT/'results/tables'/f'{TASK}_output_manifest_v1a.csv',rows)
assert all((ROOT/r['path']).stat().st_size==r['bytes'] and sha(ROOT/r['path'])==r['sha256'] for r in rows)
put(RUN/'output_manifest_verification.json',dict(utc=now(),status='PASS',artifacts=len(rows),csv_tables=sum(r['data_rows']!='NA' for r in rows),manifest_sha256=sha(RUN/'output_manifest.csv'),published_manifest_sha256=sha(ROOT/'results/tables'/f'{TASK}_output_manifest_v1a.csv'),all_hashes_and_sizes_match=True,manifest_self_hash_excluded=True,cached_package_binaries_in_environment_manifest=True))
print(json.dumps(dict(status='SEALED',artifacts=len(rows),csv_tables=sum(r['data_rows']!='NA' for r in rows),report=str(report)),ensure_ascii=False))
