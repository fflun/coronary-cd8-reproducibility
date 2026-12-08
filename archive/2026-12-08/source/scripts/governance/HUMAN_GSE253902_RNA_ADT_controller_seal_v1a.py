"""Seal a controller decision, not scientific analysis. No expression/model imports."""
import csv,datetime,hashlib,json,pathlib,shutil,subprocess
ROOT=pathlib.Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01'
D=ROOT/'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/controller_acceptance01'
T=ROOT/'results/tables'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def rec(p):return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def save(p,x):
    with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
ev=json.loads((D/'evidence_receipt.json').read_text(encoding='utf-8-sig'))
pr=json.loads((D/'process_identity_supplement.json').read_text(encoding='utf-8-sig'))
assert pr['relevant_running_processes']==0 and ev['analysis_scripts_invoked'] is False
source=ROOT/ev['submitted_manifest']['path']
assert sha(source)==ev['submitted_manifest']['sha256']
with source.open(encoding='utf-8-sig',newline='') as f:
    for r in csv.DictReader(f):
        p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],r['path']
assert sha(ROOT/'STATUS.md')==ev['STATUS']['sha256']
report=ROOT/'reports'/f'{TASK}_controller_acceptance_v1a.md'
assert 'ACCEPT WITH LIMITATIONS / FROZEN / CLOSED FOR AUTHORIZED SCOPE' in report.read_text(encoding='utf-8')
revision=ev['submitted_manifest']['sha256']
cats=[
 ('completeness','问题与交付完整性','四类解释均报告；未解决的问题保持不可评价而非生物学阴性'),
 ('clarity','分析可读性','四类文档与本裁决一致；不改原封包'),
 ('visual','视觉/交互一致性','四幅已核PNG字节一致；无交互组件'),
 ('authority','来源与权限','设计、用户授权及提交版本可追溯'),
 ('accuracy','数值准确性','复用已有独立数值检查；本轮无新科学计算'),
 ('within','图内一致性','复用已核图注和图件；背景NA不补零'),
 ('sources','完整来源链接','无仪表盘source-detail界面；文件manifest保留溯源'),
 ('cross','跨文件一致性','设计与执行、表与解释、当前与历史区分'),
 ('controls','质量控制','边界/NA/患者分母保留；旧进程回执查询缺口已补证'),
 ('conclusions','结论支持','不授予Tpex或ordinary-memory唯一解释，不授予疾病/因果推断')]
categories=[dict(id=i,label=l,applicable=i!='sources',assessment=a,**({'reason':a} if i=='sources' else {})) for i,l,a in cats]
units=[]
def unit(i,label,kind,cc,evidence):
    units.append(dict(id=i,label=label,kind=kind,revision=revision,categories={c:dict(checks=[dict(id=i+'-'+c,state='passed',evidence=evidence,revision=revision)],findings=[]) for c in cc}))
for label in ['ordinary-naive-Tcm','ordinary-GZMK-memory','activation-memory','Tpex-related']:
    unit('question-'+label,label,'question',['completeness','conclusions'],[str(report.relative_to(ROOT))+' sections 3-4',f'results/tables/{TASK}_competing_explanation_evidence_v1a.csv'])
for name in ['methods','integrated_report','competing_explanation_evidence','figure_legends']:
    sourcepath=f'results/tables/{TASK}_{name}_v1a.csv' if name=='competing_explanation_evidence' else f'reports/{TASK}_{name}_v1a.md'
    unit('text-'+name,name,'component',['clarity'],[sourcepath,str(report.relative_to(ROOT))])
for n in range(1,5):
    unit('figure-'+str(n),'Figure '+str(n),'component',['visual','within'],['results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/visual_QA_v1a.json',str((D/'evidence_receipt.json').relative_to(ROOT))])
for name in ['frozen-design','user-stop-and-continuation-grant','submitted-version']:
    unit('authority-'+name,name,'control',['authority'],[str((D/'evidence_receipt.json').relative_to(ROOT)),str(report.relative_to(ROOT))+' sections 2-3'])
for name in ['lineage-anchor-denominators','continuous-relationships','patient-contrasts','sensitivity-LOO']:
    unit('values-'+name,name,'component',['accuracy'],[f'results/tables/{TASK}_independent_full_checks_v1a.csv',f'results/tables/{TASK}_independent_result_checks_v1a.csv',str(report.relative_to(ROOT))+' section 4'])
for name in ['design-vs-execution','tables-vs-interpretation','current-vs-historical-state']:
    unit('cross-'+name,name,'comparison',['cross'],[str(report.relative_to(ROOT)),str((D/'evidence_receipt.json').relative_to(ROOT))])
for name in ['lineage','NA-background','patient-coverage','process-identity']:
    unit('control-'+name,name,'control',['controls'],[str(report.relative_to(ROOT))+' sections 3-5',str((D/('process_identity_supplement.json' if name=='process-identity' else 'evidence_receipt.json')).relative_to(ROOT))])
save(D/'review_coverage.json',dict(version=1,artifact=dict(identity=TASK,revision=revision,view='Submitted v1a package; controller acceptance only'),categories=categories,units=units))
helper=pathlib.Path('C:/Users/CYZ20/.codex/plugins/cache/openai-curated-remote/data-analytics/1.0.11/skills/validate-data/scripts/summarize-coverage.mjs')
r=subprocess.run(['C:/Program Files/nodejs/node.exe',str(helper),str(D/'review_coverage.json'),'--scorecard'],capture_output=True,text=True,encoding='utf-8',timeout=30)
assert r.returncode==0,r.stderr
with (D/'coverage_scorecard.md').open('x',encoding='utf-8') as f:f.write(r.stdout)
shutil.copy2(ROOT/'PROJECT_CURRENT.md',D/'PROJECT_CURRENT.after.md')
freeze=dict(task=TASK,version='v1a',adjudicated_at=datetime.datetime.now(datetime.timezone.utc).isoformat(),
 status='ACCEPT WITH LIMITATIONS / FROZEN / CLOSED FOR AUTHORIZED SCOPE',
 scientific_grade='UNRESOLVED_COVERAGE_OR_BACKGROUND',TARGET_IDENTITY='NOT UPGRADED',
 accepted_output_manifest=rec(source),controller_report=rec(report),evidence_receipt=rec(D/'evidence_receipt.json'),
 process_query_correction=rec(D/'process_identity_supplement.json'),
 process_correction_scope='Old query validity superseded by exact-name live check; original receipt and stop history retained',
 original_scientific_artifacts_modified=False,new_scientific_computations=0,analysis_scripts_invoked=False,
 model_restart_authorized=False,downstream_authorized=False,heartbeat_status='PAUSED',
 administrative_before=rec(D/'PROJECT_CURRENT.before.md'),administrative_after_snapshot=rec(D/'PROJECT_CURRENT.after.md'),
 STATUS_unchanged=rec(ROOT/'STATUS.md'),acceptance_does_not_mean='Tpex identity confirmed; ordinary memory proven; biological absence; antibody positivity calibrated')
freezePath=T/f'{TASK}_controller_freeze_v1a.json';save(freezePath,freeze)
log=ROOT/'logs'/f'{TASK}_controller_acceptance_v1a.log'
with log.open('x',encoding='utf-8') as f:
    for event in [dict(event='EVIDENCE_REVIEW',receipt=freeze['evidence_receipt']),dict(event='PROCESS_QUERY_CORRECTION',receipt=freeze['process_query_correction']),dict(event='FORMAL_CLOSEOUT',status=freeze['status'],grade=freeze['scientific_grade'],new_scientific_computations=0,freeze=rec(freezePath))]:
        f.write(json.dumps(event,ensure_ascii=False)+'\n')
sealed=log.with_suffix('.log.sealed');assert not sealed.exists();shutil.copyfile(log,sealed)
files=list(D.rglob('*'))+[report,freezePath,log,sealed,pathlib.Path(__file__).resolve(),ROOT/'scripts/governance/HUMAN_GSE253902_RNA_ADT_controller_acceptance_v1a.ps1']
rows=[rec(p) for p in sorted(set(files)) if p.is_file()]
out=T/f'{TASK}_controller_acceptance_manifest_v1a.csv'
with out.open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(rows)
for r in rows:assert sha(ROOT/r['path'])==r['sha256']
print(json.dumps(dict(status=freeze['status'],scientific_grade=freeze['scientific_grade'],original_manifest_unchanged=sha(source)==revision,controller_artifacts=len(rows),decision_sha256=sha(freezePath),controller_manifest_sha256=sha(out),new_scientific_computations=0),ensure_ascii=False,indent=2))
