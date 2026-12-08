"""Read-only output verification and delivery receipt; does not run scientific analysis."""
import csv, json, hashlib, math
from pathlib import Path
from datetime import datetime,timezone

R=Path(__file__).resolve().parents[2]
TASK='HUMAN-CORONARY-HLAII-CLINICAL-CONTEXT-01'
RUN=R/'results/HUMAN_CORONARY_HLAII_CLINICAL_CONTEXT_01_v1'
T=R/'results/tables'; P=TASK+'_v1_'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def put(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
checks=0
manifest=read(T/(P+'output_manifest.csv'))
for r in manifest:
    p=R/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'];checks+=1
for r in read(T/(P+'input_integrity.csv')):
    p=R/r['path'];assert sha(p)==r['sha256']==r['post_sha256'];checks+=1
cov=read(T/(P+'coverage.csv'));eff=read(T/(P+'clinical_effects.csv'));loo=read(T/(P+'leave_one_unit_out.csv'))
ep=read(T/(P+'unit_endpoints.csv'));qc=read(T/(P+'qc.csv'))
assert len(cov)==26 and len(ep)==26*2*17 and len(eff)==7*17 and len(loo)==14*17
assert len(qc)==24 and all(r['status']=='PASS' for r in qc);checks+=5
assert sum(int(r['fixed_pairs']) for r in cov if r['primary_included']=='True')==103;checks+=1
for g in ('ICM','NICM'):
    assert sum(r['primary_included']=='True' and r['group']==g for r in cov)==7;checks+=1
    assert sum(r['primary_included']=='True' and r['matched_balanced']=='True' and r['group']==g for r in cov)==5;checks+=1
for r in eff:
    d=float(r['ICM_mean_delta'])-float(r['NICM_mean_delta'])
    assert math.isclose(d,float(r['clinical_delta_ICM_minus_NICM']),abs_tol=1e-10);checks+=1
log=R/'logs'/(TASK+'_v1.log');assert log.read_bytes()==log.with_suffix('.log.sealed').read_bytes();checks+=1
admin=[]
for f in ('PROJECT_CURRENT.md','STATUS.md'):
    pre=RUN/'administrative_before'/f;post=R/f
    admin.append(dict(path=f,pre_sha256=sha(pre),post_sha256=sha(post),changed=sha(pre)!=sha(post),meaning='Authorized administrative update, not scientific input drift'))
put(RUN/'administrative_update.json',admin)
put(RUN/'delivery_verification.json',dict(status='PASS',checks=checks,computation_manifest_files=len(manifest),
    counts=dict(coverage=26,endpoints=len(ep),clinical_effects=len(eff),LOO=len(loo)),
    scientific_inputs_unchanged=10,analysis_rerun=False,checked_utc=datetime.now(timezone.utc).isoformat()))
source_rows=[]
for g in ['HLA-DRA','HLA-DRB1','HLA-DPA1','HLA-DPB1','CD69']:
    r=next(r for r in eff if r['view']=='P17_MATCHED' and r['endpoint']==g+'__detection_pp')
    source_rows.append(dict(gene=g,ICM_delta_pp=float(r['ICM_mean_delta']),NICM_delta_pp=float(r['NICM_mean_delta']),
        difference_pp=float(r['clinical_delta_ICM_minus_NICM']),ICM_units=7,NICM_units=7))
payload={'schemaVersion':1,'items':[{'id':'clinical-context','title':'ICM与NICM背景中的CD8状态差值',
    'queries':[{'id':'existing-unit-comparison','source':{'label':'冻结摘要的临床背景比较',
      'files':[P+'clinical_effects.csv',P+'robustness.csv',P+'coverage.csv'],
      'caveats':['单位为工作样本，不是已确认独立患者；未计算P值。','不是健康对照或症状比较。','HLA基因方向不统一，效应大小受质量匹配与样本构成影响。']},
      'columns':[{'field':'gene','label':'基因'},{'field':'ICM_delta_pp','label':'ICM群8减群0（百分点）'},
                 {'field':'NICM_delta_pp','label':'NICM群8减群0（百分点）'},
                 {'field':'difference_pp','label':'ICM减NICM（百分点）'},'ICM_units','NICM_units'],
      'rows':source_rows,'preview':{'kind':'partial','note':'四个预定HLA主终点及CD69辅助指标；完整结果包括全部8基因和既有分数。'},
      'methods':[{'language':'calculation','code':'逐样本Δ = 100 × (群8检出数/群8细胞数 − 群0检出数/群0细胞数)。临床D = ICM样本Δ的等权平均 − NICM样本Δ的等权平均。主比较各7工作样本，使用既有固定质量匹配。'}]}]}]}
put(RUN/'sources_receipt.json',payload)
closurelog=R/'logs'/(TASK+'_v1_closeout.log')
closurelog.write_text(json.dumps({'utc':datetime.now(timezone.utc).isoformat(),'verification_checks':checks,
    'technical_repair':'Exact GSE314596_ namespace prefix removal; first failure before clinical outcomes; see technical_repair_log.md; synthetic preflight repeated.',
    'source_inputs_unchanged':10,'analysis_rerun':False,'status':'COMPLETE / EXPLORATORY CLINICAL-CONTEXT SIGNAL WITH LIMITATIONS / STOPPED'},ensure_ascii=False,indent=2),encoding='utf-8')
closurelog.with_suffix('.log.sealed').write_bytes(closurelog.read_bytes())
paths=set(RUN.rglob('*')) | set(T.glob(P+'*.csv')) | {R/'reports'/(TASK+'_completion_v1.md'),R/'reports/tasks'/(TASK+'_plan_v1.md'),
    Path(__file__),R/'scripts/atlas/human_coronary_hlaii_clinical_context01.py',log,log.with_suffix('.log.sealed'),closurelog,closurelog.with_suffix('.log.sealed')}
delivery=RUN/'delivery_manifest.json'
artifacts=[dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(paths) if p.is_file() and p!=delivery]
put(delivery,dict(task=TASK,status='COMPLETE / EXPLORATORY CLINICAL-CONTEXT SIGNAL WITH LIMITATIONS / STOPPED',
    artifacts=artifacts,self_excluded=True,administrative_after_hashes=admin))
for r in artifacts:assert sha(R/r['path'])==r['sha256']
print(json.dumps(dict(verification='PASS',checks=checks,delivery_artifacts=len(artifacts),output=str(delivery)),ensure_ascii=False))
