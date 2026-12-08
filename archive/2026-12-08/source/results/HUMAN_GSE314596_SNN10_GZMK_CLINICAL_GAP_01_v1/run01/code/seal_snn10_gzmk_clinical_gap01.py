"""Post-run delivery QA only; no model, score, or new test."""
import csv,json,hashlib,datetime,shutil,statistics
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
B=ROOT/'results/HUMAN_GSE314596_SNN10_GZMK_CLINICAL_GAP_01_v1/run01'
TASK='HUMAN-GSE314596-SNN10-GZMK-CLINICAL-GAP-01'
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
checks=[]
def ck(n,v):
 checks.append({'check':n,'passed':bool(v)})
 assert v,n
assert not (B/'output_manifest.csv').exists(),'Already sealed: inspect instead of resealing'
receipt=json.loads((B/'receipts/numeric_complete.json').read_text(encoding='utf-8'))
ck('numeric_complete',receipt['status']=='NUMERIC QA PASS')
fr=json.loads((B/'inputs'/f'{TASK}_freeze_v1.json').read_text(encoding='utf-8'))
for x in [fr['taskbook']]+fr['inputs']:
 p=Path(x['path']);ck('frozen_'+p.name,p.stat().st_size==x['bytes'] and sha(p)==x['sha256'])
for x in json.loads((B/'inputs/execution_code_freeze.json').read_text(encoding='utf-8')):
 p=Path(x['path']);ck('execution_code_'+p.name,sha(p)==x['sha256'] and sha(B/'code'/p.name)==x['sha256'])
ck('STATUS_preserved',sha(ROOT/'STATUS.md')==sha(B/'administrative_before/STATUS.md'))
d=read(B/'tables/donor_gzmk_gap.csv');cov=read(B/'tables/donor_coverage.csv')
ck('coverage26',len(cov)==len(d)==26 and len({x['sample'] for x in d})==26 and len({x['patient'] for x in d})==26)
main=[x for x in d if x['eligible5']=='True'];wide=[x for x in d if x['eligible3']=='True']
ck('main12_wide16',len(main)==12 and len(wide)==16 and 'sample37' in {x['sample'] for x in main})
ck('no_zero_fill',all(x['delta']=='NA' and x['score10']=='NA' for x in d if x['n10']=='0'))
lo=read(B/'tables/primary_leave_one_donor_out.csv')
ck('LOO12_exact',len(lo)==12 and {x['omitted_sample'] for x in lo}=={x['sample'] for x in main})
for name in ['ge3_sensitivity.csv','primary_leave_one_donor_out.csv','depth_context.csv','depth_group_summary.csv','state_score_context_no_tests.csv']:
 rows=read(B/'tables'/name);ck('no_extra_P_'+name,all('p'!=k.lower() and 'p_value'!=k.lower() for k in rows[0]))
dep=read(B/'tables/depth_context.csv');old=read(ROOT/'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/depth_by_donor_group.csv')
lookup={(x['sample'],x['cluster']):x for x in old}
ck('depth32',len(dep)==32 and len({(r['sample'],r['metric']) for r in dep})==32)
for x in dep:
 m=x['metric'];a=lookup[(x['sample'],'10')];b=lookup[(x['sample'],'6')]
 for side,src in [('group10',a),('group6',b)]:
  for key in ['q25','median','q75']:ck(f"{x['sample']}_{m}_{side}_{key}",float(x[f'{side}_{key}'])==float(src[f'{m}_{key}']))
 ck(f"{x['sample']}_{m}_overlap",(x['IQR_overlap']=='True')==(max(float(a[m+'_q25']),float(b[m+'_q25']))<=min(float(a[m+'_q75']),float(b[m+'_q75']))))
for r in read(B/'tables/depth_group_summary.csv'):
 z=[x for x in dep if x['HF']==r['HF'] and x['metric']==r['metric'] and (r['threshold']=='3' or x['eligible5']=='True')]
 ck('depth_summary_'+r['threshold']+r['HF']+r['metric'],len(z)==int(r['n_total']) and sum(x['IQR_overlap']=='True' for x in z)==int(r['IQR_overlap']))
ck('main_single_row',len(read(B/'tables/primary_comparison.csv'))==1)
ck('formal_R_success_once',len(list((B/'logs').glob('R_run_*.stdout')))==1 and (B/'logs/R_run_1.stderr').stat().st_size==0)
for name in ['01_primary_and_ge3','02_LOO_and_depth']:
 for ext in ['png','pdf']:
  p=B/'figures'/f'{name}.{ext}';ck('figure_'+p.name,p.exists() and p.stat().st_size>1000)
  ck('format_'+p.name,p.read_bytes().startswith(b'\x89PNG' if ext=='png' else b'%PDF'))
ck('visual_review_receipt',(B/'receipts/visual_QA.json').exists())
shutil.copy2(Path(__file__),B/'code'/Path(__file__).name)
dump(B/'receipts/final_delivery_QA.json',{'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'status':'PASS','checks':checks,'count':len(checks),'statistics_rerun':False,'expression_read':False,'admin_current_updated':sha(ROOT/'PROJECT_CURRENT.md')!=sha(B/'administrative_before/PROJECT_CURRENT.md'),'STATUS_unchanged':True,'outcome':'EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW'})
with (B/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'event':'SEALED_EXECUTION_COMPLETE','extra_delivery_checks':len(checks),'next':'STOP / AWAITING ORCHESTRATOR REVIEW'})+'\n')
shutil.copy2(B/'logs/execution.jsonl',B/'logs/execution.jsonl.sealed')
files=sorted(p for p in B.rglob('*') if p.is_file())+[ROOT/f'reports/{TASK}_executor_evidence.md']
rows=[{'path':str(p),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files]
with (B/'output_manifest.csv').open('w',encoding='utf-8',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
for r in read(B/'output_manifest.csv'):
 p=Path(r['path']);assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256']
print(json.dumps({'manifest_files':len(rows),'delivery_checks':len(checks),'status':'SEALED; AWAITING REVIEW'}))
