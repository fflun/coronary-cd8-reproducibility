"""Seal only this readiness delivery. Does not rerun or authorize validation."""
import json,csv,sys,collections,hashlib
from pathlib import Path
import HUMAN_GSE246315_READINESS_01 as a
R,T,W,S=a.ROOT,a.TABLE,a.WORK,a.SOURCE
manifest=T/f'{a.TASK}_output_manifest_v1.csv'
if manifest.exists():
    rr=a.rows(manifest)
    assert all((R/r['path']).stat().st_size==int(r['bytes']) and a.sha(R/r['path'])==r['sha256'] for r in rr)
    print('ALREADY SEALED; VERIFIED',len(rr));raise SystemExit(0)
qa=[]
def ck(k,b,d=''):qa.append(dict(check=k,result='PASS' if b else 'FAIL',detail=d))
for r in a.rows(T/f'{a.OLD}_output_manifest_v1.csv'):
    p=R/r['path'];ck('preserved_inventory:'+r['path'],p.exists() and p.stat().st_size==int(r['bytes']) and a.sha(p)==r['sha256'])
for r in a.rows(T/f'{a.TASK}_source_manifest_v1.csv'):
    p=R/r['path'];ck('source:'+p.name,p.stat().st_size==int(r['bytes']) and a.sha(p)==r['sha256'])
for p in sorted(T.glob(a.TASK+'*_v1.csv')):
    with p.open(encoding='utf-8-sig',newline='') as f:
        rr=csv.reader(f);hdr=next(rr);rows=list(rr)
    ck('csv_width:'+p.name,len(set(hdr))==len(hdr) and all(len(r)==len(hdr) for r in rows),f'rows={len(rows)},columns={len(hdr)}')
pr=a.rows(T/f'{a.TASK}_input_integrity_v1.csv')
ck('science_controls_unchanged',all(r['unchanged']=='True' for r in pr if r['scope']=='PROTECTED_INPUT'))
ck('admin_before_saved',a.sha(W/'PROJECT_CURRENT.before.md')==next(r['sha256'] for r in pr if r['scope']=='ADMIN_NAV_WITH_BACKUP'))
requests=[json.loads(x) for x in (W/'source_requests.jsonl').read_text().splitlines()]
fail=[r for r in requests if r['result']=='FAILED']
ck('bounded_supplement_failures_logged',len(fail)==2 and all(r['file']=='supplementary_tables_1_12.xlsx' for r in fail),'SSL EOF twice; no alternate download of same file attempted')
ck('next_task_unstarted',json.loads((T/f'{a.TASK}_next_task_freeze_v1.json').read_text())['status']=='DESIGN_FROZEN_NOT_DISPATCHED_NOT_STARTED')
(W/'PROJECT_CURRENT.after.md').write_bytes((R/'PROJECT_CURRENT.md').read_bytes())
(W/'execution_environment.json').write_text(json.dumps(dict(python=sys.version,executable=sys.executable,analysis='standard-library metadata/barcode/feature/header audit',external_packages_installed=False,SSH_used=False,server_analysis_started=False,matrix_full_payload_read=False,new_validation=False),indent=2),encoding='utf-8')
receipt={'schemaVersion':1,'items':[
 {'id':'inventory-close','title':'资源审计已收口，50项不等于50独立队列','queries':[{'id':'inventory-manifest','source':{'label':'本地资源审计验收','files':[{'label':'inventory acceptance checks'}],'caveats':['50条包括相关系列和重复研究来源；GSE253903历史遗漏机制仍UNKNOWN。'],'evidenceFlow':[{'kind':'validation','title':'本轮核验','detail':'36项原manifest大小及SHA256一致，主清单和角色表各50个唯一dataset_id。'}]}}]},
 {'id':'new-patients','title':'新增12患者、13,840作者CD8','queries':[{'id':'author-cell-bridge','source':{'label':'作者注释、GEO与ENA逐键桥接','links':[{'label':'作者公开仓库','url':'https://github.com/giannarelli-lab/Immune-checkpoint-landscape-of-human-atherosclerosis-and-influence-of-cardiometabolic-factors'}],'caveats':['12位匿名患者对应12个GEX库和24个技术run，研究内独立性可用，不宣称实名或基因型跨研究去重。','作者CD8中包含1,022个MAIT标签，不是本项目新core。'],'evidenceFlow':[{'kind':'validation','title':'条码闭合','detail':'新增53,026作者注释细胞均与各自GSM公开barcodes精确对应，CD8合计13,840。'}]},'columns':['new_patient_units','technical_runs','author_CD8','MAIT_in_author_CD8'],'rows':[{'new_patient_units':12,'technical_runs':24,'author_CD8':13840,'MAIT_in_author_CD8':1022}]}]},
 {'id':'module-only','title':'仅模块准备度通过，不是候选配对验证','queries':[{'id':'rules-coverage','source':{'label':'冻结定义与准备度门禁','files':[{'label':'gene coverage and controller decision'}],'caveats':['19/19和845/853指feature字典定位，不是非零检出或效应验证。','A/B使用来源内分位且C1无冻结外推分类器，新候选及参照数保持NA。','只读取矩阵压缩头，完整数值审计仍是未来M0必需项；未运行正式验证。'],'evidenceFlow':[{'kind':'result','title':'准备度裁决','detail':'PASS_FOR_MODULE_VALIDATION_ONLY。11位患者具有预定作者Naive与GZMK EM比较的细胞覆盖，下一任务仅冻结，未启动。'}]},'columns':['definition_genes_locatable','reported_genes_locatable','tested_features_exact_id','paired_candidate_ready'],'rows':[{'definition_genes_locatable':'25/25','reported_genes_locatable':'19/19','tested_features_exact_id':'845/853','paired_candidate_ready':False}]}]}
]}
(W/'sources_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
a.out('delivery_QA',qa)
assert not [r for r in qa if r['result']=='FAIL']
a.log(f'DELIVERY_QA {len(qa)} PASS; administrative nav updated with snapshots; all downstream execution remains stopped.')
files=set(T.glob(a.TASK+'*_v1.*'))
files.update(W.rglob('*'))
files.update([R/'reports'/f'{a.TASK}_integrated_report_v1.md',R/'reports'/f'{a.OLD}_controller_acceptance_v1.md',R/'reports/tasks'/f'{a.TASK}_authorization_addendum_v1.md',R/'reports/tasks/HUMAN-GSE246315-MODULE-VALIDATION-01_executor_task_v1.md',a.LOG])
files.update((R/'scripts/governance').glob('HUMAN_GSE246315_READINESS_01*.py'))
records=[]
for p in sorted(files):
    if not p.is_file() or p==manifest:continue
    row=dict(path=str(p.relative_to(R)),bytes=p.stat().st_size,sha256=a.sha(p),rows='NA')
    if p.suffix=='.csv':row['rows']=len(a.rows(p))
    records.append(row)
with manifest.open('w',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256','rows']);w.writeheader();w.writerows(records)
assert all((R/r['path']).stat().st_size==r['bytes'] and a.sha(R/r['path'])==r['sha256'] for r in records)
print(json.dumps(dict(qa=len(qa),manifest_files=len(records),manifest_sha256=a.sha(manifest),taskbook_sha256=a.sha(R/'reports/tasks/HUMAN-GSE246315-MODULE-VALIDATION-01_executor_task_v1.md')),ensure_ascii=False))
