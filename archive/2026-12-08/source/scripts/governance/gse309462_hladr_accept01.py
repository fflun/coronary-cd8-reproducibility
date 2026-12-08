"""Controller acceptance checks. Existing tables only; no model/statistical re-run."""
from pathlib import Path
import json,csv,hashlib,datetime,shutil,statistics
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_v1/run01'
OUT=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_acceptance_v1'
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def save(p,v):
 with p.open('x',encoding='utf-8') as f:json.dump(v,f,ensure_ascii=False,indent=2)
assert not OUT.exists(),'Acceptance directory already exists: inspect, do not overwrite'
OUT.mkdir()
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(ROOT/n,OUT/(n+'.before'))
manifest=js(RUN/'output_manifest.json');msha=js(RUN/'output_manifest_sha256.json')['sha256']
assert sha(RUN/'output_manifest.json')==msha
checked=[]
for x in manifest['files']:
 p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path'];checked.append(x['path'])
post=js(RUN/'input_post_local.json')
for x in post['files']:
 p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path']
checks=js(RUN/'independent_review.json');assert checks['status']=='PASS' and checks['n_checks']==341
assert js(RUN/'visual_qa.json')['status']=='PASS'
assert js(RUN/'remote_final/science_exit.json')['exit']==0
assert js(RUN/'ssh05_completion.json')['task_process_active'] is False
table=read(RUN/'remote_final/patient_endpoints.csv')
main=next(r for r in read(RUN/'remote_final/comparison_results.csv') if r['branch']=='primary_ge5')
ids=main['patients'].split(';');ep=[r for r in table if r['mode']=='original' and r['sample'] in ids]
d={r['sample']:100*(int(r['cytotoxic_detected'])/int(r['cytotoxic_n'])-int(r['memory_detected'])/int(r['memory_n'])) for r in ep}
effect=statistics.mean(d[r['sample']] for r in ep if r['group']=='symptomatic')-statistics.mean(d[r['sample']] for r in ep if r['group']=='asymptomatic')
assert abs(effect-float(main['D']))<1e-10
assert int(main['extreme'])/int(main['permutations'])==float(main['P'])
cor=read(ROOT/'results/tables/HUMAN-CORONARY-HLADRB1-ICM-NICM-EXPLORATORY-01_v1_statistics.csv')[0]
assert abs(float(cor['mean_ICM'])-float(cor['mean_NICM'])-float(cor['D_pp']))<1e-10
save(OUT/'acceptance_checks.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='PASS',manifest_sha256=msha,manifest_records_checked=len(checked),frozen_input_files_checked=len(post['files']),reused_independent_checks=341,reused_visual_checks=2,primary_arithmetic_from_denominators=effect,primary_P=float(main['P']),clinical_result='INCONCLUSIVE_GROUP_DIFFERENCE',coronary_D=float(cor['D_pp']),coronary_P=float(cor['P_exploratory']),coronary_and_carotid_clinical_groups_equivalent=False,no_new_expression=True,no_new_statistical_test=True,process_exit_receipt_reused=True))
comparison=[dict(cohort='GSE314596',unit='working sample; independence conditional',contrast='ICM minus NICM',n='7/7',D_pp=float(cor['D_pp']),P=float(cor['P_exploratory']),interpretation='NICM has larger cytotoxic-minus-memory detection gap; exploratory'),dict(cohort='GSE309462',unit='author patient/sample labels',contrast='symptomatic minus asymptomatic',n='5/5',D_pp=effect,P=float(main['P']),interpretation='Symptomatic has larger cytotoxic-minus-memory detection gap; exploratory')]
with (OUT/'cross_context_comparison.csv').open('x',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(comparison[0]));w.writeheader();w.writerows(comparison)
receipt=dict(schemaVersion=1,items=[dict(id='hla-clinical-acceptance',title='HLA-DRB1：两个不同临床情境下的探索性结果',queries=[dict(id='frozen-cross-context',source=dict(label='已冻结主分析及验收核对',files=[dict(label='GSE309462 comparison_results.csv'),dict(label='GSE314596 statistics.csv'),dict(label='acceptance_checks.json')],caveats=['两队列均比较细胞毒减记忆的RNA检出差距，但ICM/NICM与有/无症状不是等价分组。','两项主检验均未确立临床关联；不能称同向独立复现。','本轮不改变原主终点、名单、阈值或敏感性，不挑选最小P值。']),columns=list(comparison[0]),rows=comparison)])])
save(OUT/'sources_receipt.json',receipt)
print(json.dumps(js(OUT/'acceptance_checks.json'),ensure_ascii=False))
