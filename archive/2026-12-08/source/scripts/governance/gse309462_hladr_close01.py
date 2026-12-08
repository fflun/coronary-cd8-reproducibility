"""Local evidence packaging only; no expression read, statistics, or SSH launch."""
from pathlib import Path
import datetime,json,hashlib,shutil,csv
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01'
RUN=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_v1/run01'
R=RUN/'remote_final'
def load(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def save(p,v):
 with p.open('x',encoding='utf-8') as f:json.dump(v,f,ensure_ascii=False,indent=2)
def rec(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
assert not (RUN/'closeout_receipt.json').exists(),'Already packaged: inspect instead of duplicate'
assert load(R/'science_exit.json')['exit']==0
assert load(RUN/'ssh05_completion.json')['task_process_active'] is False
assert load(RUN/'independent_review.json')['n_checks']==341
assert load(RUN/'delivery_verification.json')['status']=='PASS'
assert len(load(R/'environment_preflight.json')['checks'])==20
assert all(x['unchanged'] for x in load(R/'input_post.json')['files'])
pre=load(RUN/'input_pre_local.json');post=[]
for x in pre['files']:
 p=ROOT/x['path'];assert sha(p)==x['sha256'] and p.stat().st_size==x['bytes'];post.append(rec(p))
for x in pre['archives']:
 p=ROOT/x['source_path'];assert sha(p)==x['sha256'] and p.stat().st_size==x['bytes'];post.append(rec(p))
save(RUN/'input_post_local.json',dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='PASS',frozen_files=50,source_archives=12,files=post))
assert sha(ROOT/'scripts/governance/gse309462_hladr_gap01.py')==load(R/'config.json')['script_sha256']
assert (R/'science.stderr').stat().st_size==0 and (R/'supervisor.stderr').stat().st_size==0
assert sha(R/'execution.jsonl')==sha(R/'execution.jsonl.sealed')
save(RUN/'visual_qa.json',dict(status='PASS',review='Both full-resolution PNGs displayed and visually checked by controller assistant; no rerender or science changes',checks=['patient labels, groups and denominators match endpoint table','axes, marks and titles readable','confidence intervals not clipped','LOO marks not called confidence intervals','Sample1 sensitivity-only footnote and Sample4 retention visible'],files=[rec(p) for p in sorted((ROOT/'results/figures').glob(TASK+'_*_v1.png'))]))
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 shutil.copyfile(ROOT/name,RUN/(name+'.after'))
 admin.append(dict(file=name,before=rec(RUN/(name+'.before')),after=rec(RUN/(name+'.after')),classification='AUTHORIZED_ADMIN_UPDATE_NOT_SCIENTIFIC_DRIFT'))
save(RUN/'administrative_version_receipt.json',admin)
with (R/'comparison_results.csv').open(encoding='utf-8-sig',newline='') as f:rows=list(csv.DictReader(f))
receipt={'schemaVersion':1,'items':[{'id':'gse309462-hladr-executed','title':'GSE309462症状状态差距：已完成限定比较','queries':[{'id':'frozen-patient-comparison','source':{'label':'冻结任务书、逐患者端点、主检验与预定敏感性','files':[{'label':'patient_endpoints.csv'},{'label':'comparison_results.csv'},{'label':'leave_one_patient_out.csv'},{'label':'independent_review.json'}],'caveats':['患者等权；比较强细胞毒减记忆的RNA检出差，不是蛋白阳性率。','5/5主比较P=74/252=0.29365，未确立症状关联。','方向保留但效应幅度、深度匹配小分母及区间宽度仍限制解释。','Sample4、作者QC版本、患者桥与症状时间窗限制保留；不推断因果或Tpex。']},'columns':['比较','有症状','无症状','差距百分点','95%近似区间'],'rows':[{'比较':r['branch'],'有症状':int(r['n_sym']),'无症状':int(r['n_asym']),'差距百分点':round(float(r['D']),4),'95%近似区间':f"{float(r['CI_low']):.2f} to {float(r['CI_high']):.2f}"} for r in rows]}]}]}
save(RUN/'sources_receipt.json',receipt)
# This notebook is a read-only navigation receipt, not a second executable model.
save(RUN/'evidence_navigation.ipynb',dict(nbformat=4,nbformat_minor=5,metadata={'language_info':{'name':'python'}},cells=[dict(cell_type='markdown',id='scope',metadata={},source=['# GSE309462 HLA-DRB1 evidence receipt\n','Execution finished; no reanalysis cells. Frozen rule: >=5 primary, >=3 sensitivity; one patient-level endpoint.\n','Primary D=8.7370 percentage points; approximate 95% CI [-9.8343,27.3083]; P=74/252.\n','See remote_final/patient_endpoints.csv, comparison_results.csv, primary_permutations.csv, depth_coverage.csv and leave_one_patient_out.csv; methods in taskbook_snapshot.md.\n','341 independent checks in independent_review.json; detailed interpretation in the central executor report.\n','All models, memberships and thresholds fixed; no downstream authorization.'])]))
now=datetime.datetime.now(datetime.timezone.utc).isoformat()
with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now,event='LOCAL_EVIDENCE_PACKAGE_COMPLETE',status='AWAITING_CONTROLLER_REVIEW',scientific_status='INCONCLUSIVE_GROUP_DIFFERENCE',new_analysis=False,visual_qa='PASS',independent_checks=341))+'\n')
shutil.copyfile(RUN/'execution.jsonl',RUN/'execution.jsonl.sealed')
save(RUN/'closeout_receipt.json',dict(time=now,technical_status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED',scientific_status='INCONCLUSIVE_GROUP_DIFFERENCE',direction_label='DIRECTION_RETAINED',formal_controller_acceptance=False,remote_delivered_files=53,local_independent_checks=341,synthetic_checks=20,figures_visual_qa=2,protected_local_inputs=50,protected_archives=12,protected_remote_inputs=36,scientific_exit=0,process_stopped_receipt='ssh05_completion.json',new_scientific_analysis_during_closeout=False,next_analysis_authorized=False))
files=[p for p in RUN.rglob('*') if p.is_file()]
files += list((ROOT/'results/tables').glob(TASK+'_*_v1.csv'))+list((ROOT/'results/figures').glob(TASK+'_*_v1.png'))
files += [ROOT/'reports'/f'{TASK}_executor_evidence_v1.md']+list((ROOT/'scripts/governance').glob('gse309462_hladr_*.py'))
records=[rec(p) for p in sorted(set(files))]
save(RUN/'output_manifest.json',dict(time=now,scope='run evidence, formal tables/figures/report, implementation; self excluded; administrative before/after snapshots are immutable receipts',files=records))
manifest=rec(RUN/'output_manifest.json');save(RUN/'output_manifest_sha256.json',manifest)
for x in records:
 p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
print(json.dumps(dict(status='PACKAGED / AWAITING CONTROLLER REVIEW',files=len(records),manifest_sha256=manifest['sha256'])))
