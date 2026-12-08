"""Seal the controller's new writing/acceptance package; never modify prior results."""
from pathlib import Path
import csv, hashlib, json
from datetime import datetime, timezone

ROOT=Path(__file__).resolve().parents[2]
OLD='HUMAN-GSE253903-RESTRICTED-PATHWAY-ANALYSIS-01'
TASK='HUMAN-GSE253903-PATHWAY-REVIEW-WRITING-01'
TAB=ROOT/'results/tables'
OUT=ROOT/'results/HUMAN_GSE253903_PATHWAY_REVIEW_WRITING_01_v1'
WORK=ROOT/'results/HUMAN_GSE253903_RESTRICTED_PATHWAY_ANALYSIS_01_v1/run01'

def sha(p): return hashlib.file_digest(Path(p).open('rb'),'sha256').hexdigest()
def item(p): return dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
def write_new(p,data):
    with p.open('x',encoding='utf-8') as f: json.dump(data,f,ensure_ascii=False,indent=2)

check=json.loads((OUT/'verification_receipt.json').read_text(encoding='utf-8'))
assert check['FAIL']==0 and check['PASS']==72
assert sha(ROOT/'STATUS.md')==check['STATUS_sha256']
with (TAB/f'{OLD}_output_manifest_v1.csv').open(encoding='utf-8-sig',newline='') as f:
    for row in csv.DictReader(f):
        p=ROOT/row['path']; assert p.stat().st_size==int(row['bytes']) and sha(p)==row['sha256'],row['path']
assert sha(TAB/f'{OLD}_output_manifest_v1.csv')==check['manifest_sha256']
for row in json.loads((WORK/'protected_before.json').read_text(encoding='utf-8')):
    p=ROOT/row['path']; assert p.stat().st_size==int(row['bytes']) and sha(p)==row['sha256'],row['path']

acceptance=ROOT/f'reports/{OLD}_controller_acceptance_v1.md'
draft=ROOT/f'reports/{TASK}_manuscript_sections_v1.md'
freeze=dict(at=datetime.now(timezone.utc).isoformat(),task=OLD,controller_review_task=TASK,
 status='ACCEPT WITH INTERPRETATION LIMITATIONS / FROZEN / CLOSED FOR AUTHORIZED SCOPE',
 scope='GSE253903: 7 paired patients; 143 candidate and 467 reference cells; mixed C1; 853 non-definition genes',
 scientific_source_manifest=item(TAB/f'{OLD}_output_manifest_v1.csv'),
 evidence=[item(p) for p in [acceptance,draft,OUT/'verification_receipt.json',TAB/f'{TASK}_verification_checks_v1.csv',TAB/f'{TASK}_hash_verification_v1.csv']],
 original_artifacts_verified=287,protected_files_verified=386,read_only_checks_passed=72,
 visual_review={'PNG_figures':2,'observed_defects':0,'SVG_PDF':'hash verified; no new rendering claimed','optional_report_app':'not accepted / outside manuscript review scope'},
 original_results_rewritten=False,new_scientific_analysis=False,STATUS_unchanged=True,STATUS_sha256=check['STATUS_sha256'],
 administrative_navigation={'before':item(OUT/'PROJECT_CURRENT.before.md'),'after':item(ROOT/'PROJECT_CURRENT.md'),'not_a_scientific_input_drift':True},
 restrictions=['direction not universal significance','no MYC or complement functional confirmation','no Tpex identity','no disease or causal inference','secondary sets exploratory','no external specific-pathway replication'],
 downstream_authorized=False)
freeze_path=TAB/f'{OLD}_controller_freeze_v1.json';write_new(freeze_path,freeze)

receipt=json.loads((WORK/'sources_receipt.json').read_text(encoding='utf-8'))
card=receipt['items'][0];card['title']='已验收：4项受限Hallmark方向支持及显著性限制'
q=card['queries'][0]
q['source']['files']=[acceptance.name,draft.name,f'{OLD}_pathway_integrated_adjudication_v1.csv',f'{TASK}_verification_checks_v1.csv']
q['source']['evidenceFlow']=[dict(kind='validation',title='本轮只读验收',detail='287项交付及386项保护文件当前hash一致；72项核查无失败；独立检查27个家族现有P值的BH算术和4项主结果敏感性。未重跑富集。')]
q['source'].pop('executedAt',None)
q['capturedAt']=freeze['at']
write_new(OUT/'acceptance_sources_receipt.json',receipt)

paths=[acceptance,draft,freeze_path,ROOT/'PROJECT_CURRENT.md',OUT/'PROJECT_CURRENT.before.md',OUT/'verification_receipt.json',OUT/'acceptance_sources_receipt.json',TAB/f'{TASK}_verification_checks_v1.csv',TAB/f'{TASK}_hash_verification_v1.csv',ROOT/f'logs/{TASK}_verification_v1.log',ROOT/'scripts/governance/HUMAN_GSE253903_PATHWAY_REVIEW_WRITING_01.py',Path(__file__)]
manifest=TAB/f'{TASK}_output_manifest_v1.csv'
with manifest.open('x',encoding='utf-8-sig',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(item(p) for p in paths)
result=dict(at=freeze['at'],status='CONTROLLER ACCEPTED / WRITING COMPLETE / STOPPED',artifacts=len(paths),manifest=item(manifest),freeze_record=item(freeze_path),new_scientific_analysis=False,downstream_started=False)
write_new(OUT/'delivery_receipt.json',result)
print(json.dumps(result,ensure_ascii=False))
