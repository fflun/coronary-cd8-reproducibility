"""Package already-computed results. Does not read expression or run statistics."""
from pathlib import Path
import json, hashlib, datetime, re
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01'
OUT=ROOT/'results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1'
def read(p): return json.loads(p.read_text(encoding='utf-8'))
def sha(p): return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def rec(p): return dict(path=str(p.relative_to(ROOT)).replace('\\','/'),bytes=p.stat().st_size,sha256=sha(p))
def write(n,x):
    with (OUT/n).open('x',encoding='utf-8') as f: json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
freeze=read(OUT/'freeze.json'); checks=read(OUT/'checks.json'); results=read(OUT/'primary_results.json')
assert len(checks)==127 and all(x['pass'] for x in checks)
unchanged=[]
for k,r in freeze['inputs'].items():
    if k=='current_before': continue
    assert rec(ROOT/r['path'])==r,k
    unchanged.append(k)
assert len(unchanged)==26
snapshot=OUT/'PROJECT_CURRENT.before.md'
assert sha(snapshot)==freeze['inputs']['current_before']['sha256']
report=ROOT/'reports'/f'{TASK}_completion_v1.md'
text=report.read_text(encoding='utf-8')
for r in results:
    assert f"{r['difference_symptomatic_minus_asymptomatic']:.3f}" in text
    assert f"{r['BH_q_three_endpoints']:.3f}" in text
assert all(r['BH_q_three_endpoints']>.05 for r in results)
assert len(read(OUT/'all_permutations.json'))==105
assert len(read(OUT/'leave_one_patient_out.json'))==21
assert len(read(OUT/'sensitivity_results.json'))==9
assert len(read(OUT/'patient_deltas.json'))==78
write('administrative_update.json',{'time':stamp,'PROJECT_CURRENT_before':freeze['inputs']['current_before'],
   'PROJECT_CURRENT_after':rec(ROOT/'PROJECT_CURRENT.md'),'snapshot':rec(snapshot),
   'scientific_and_other_protected_inputs_same':unchanged,'STATUS_unchanged':True,'manuscript_changed':False})
queries=[{'id':'three-gene-contrast','source':{'label':'GSE253903 C1症状差距限定探索 v1',
 'files':[{'name':'primary_results.json'},{'name':'patient_deltas.json'},{'name':'sensitivity_results.json'}],
 'filters':['同患者同C1 A+B候选与既有参照','有症状3人，无症状4人','执行前固定CST7、GZMA、CCL4'],
 'caveats':['三个主端点均未达到BH q<0.05；不能证明无关联。','患者少，未充分调整年龄、治疗、深度与状态组成。','U和深度分支是同批数据的敏感性，不是独立复现。']},
 'summary':'比较每位患者候选减参照的表达差值，再比较两个临床组的平均差值。',
 'columns':[{'field':'gene','label':'基因'},{'field':'difference','label':'有症状减无症状的差距'},{'field':'p','label':'精确P'},{'field':'q','label':'三端点BH q'},{'field':'loo','label':'逐一剔除同向次数'}],
 'rows':[{'gene':r['gene'],'difference':r['difference_symptomatic_minus_asymptomatic'],'p':r['exact_absolute_tail_P'],'q':r['BH_q_three_endpoints'],'loo':f"{r['LOO_same_direction']}/7"} for r in results],
 'methods':[{'language':'calculation','code':'d = saved TMM log2CPM(candidate) - log2CPM(reference), prior.count = 2\nD = mean(d symptomatic) - mean(d asymptomatic)\nP = count(abs(T permuted) >= abs(T observed)) / 35\nBH correction across the 3 fixed primary endpoints; sensitivity effects only.'}]}]
write('sources_receipt.json',{'schemaVersion':1,'items':[{'id':'symptom-contrast','title':'候选—参照表达差距与症状的限定探索','queries':queries}]})
write('completion_receipt.json',{'task':TASK,'time':stamp,'status':'EXECUTION_COMPLETE_LIMITED_EXPLORATORY_EVIDENCE_STOPPED',
 'frozen_inputs_at_numeric_completion':27,'unchanged_after_administrative_update':26,'admin_document_updated':1,
 'environment_synthetic_checks':10,'numeric_and_input_checks':127,'independent_bitmask_and_scipy_checks':True,
 'patient_delta_rows':78,'primary_tests':3,'permutation_rows':105,'LOO_rows':21,'sensitivity_rows':9,
 'new_expression_read':False,'DE_refit':False,'candidate_changed':False,'downstream_started':False,'paper_updated':False})
log=ROOT/'logs'/f'{TASK}.log'
with log.open('a',encoding='utf-8') as f:
    f.write(stamp+' ENVIRONMENT_REPAIR_NOTE initial scipy import missing before real data; task-private scipy 1.16.2 installed after official wheel SHA verification; no scientific rule changed\n')
    f.write(stamp+' CLOSEOUT complete: 26 unchanged protected inputs after documented PROJECT_CURRENT administrative update; report table values and all result row counts checked; STOPPED\n')
sealed=ROOT/'logs'/f'{TASK}.log.sealed'
with sealed.open('xb') as f: f.write(log.read_bytes())
files=list(OUT.glob('*.json'))+[snapshot,OUT/'environment/dependency_receipt.json',report,
 ROOT/'reports/tasks'/f'{TASK}_executor_task_v1.md',ROOT/'scripts/atlas/HUMAN_GSE253903_C1_symptom_contrast_v1.py',Path(__file__).resolve(),log,sealed]
assert len(files)==len(set(files))
write('output_manifest.json',{'task':TASK,'time':stamp,'self_excluded':True,'environment_package_tree_excluded':'wheel hash and dependency receipt retained; no duplicate package manifest',
 'artifacts':[rec(p) for p in files]})
for a in read(OUT/'output_manifest.json')['artifacts']: assert rec(ROOT/a['path'])==a
for link in re.findall(r'\]\(([^)]+)\)',text):
    if not link.startswith('http'): assert (report.parent/link).exists(),link
assert sha(log)==sha(sealed)
print(json.dumps({'status':'CLOSED','manifest_artifacts':len(files),'log_sealed':sha(log),'report':str(report)},ensure_ascii=False))
