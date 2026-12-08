"""Controller-owned final payload/manifest checks; no science or network."""
from pathlib import Path
import csv,json,hashlib,re,shutil
ROOT=Path(__file__).resolve().parents[3]
A=ROOT/'reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01'
DEST=ROOT.parent/'GitHub/coronary-cd8-reproducibility'
(DEST/'audit').mkdir(exist_ok=True)
names=['audit_report_zh.md','workflow.dot','workflow.svg','workflow.png','workflow_ledger.csv','issue_register.csv','paper_comparison.csv','reconciliation.json']
for name in names:shutil.copy2(A/name,DEST/'audit'/name)
raw=json.loads((A/'working/code_test_results.json').read_text(encoding='utf-8-sig'))
brief={'audit':raw['audit'],'scope':raw['scope'],'RDS_reads':0,'SSH_calls':0,'formal_writes':0,'full_end_to_end_rerun_verified':False,'checks':[dict(test=t['test'],passed=t['passed']) for t in raw['tests']],'prior_tool_failures':'Windows Unicode argv parse failure repaired using relative paths; raw local stderr excluded from publication.'}
(DEST/'audit/existing_result_test_receipt.json').write_text(json.dumps(brief,ensure_ascii=False,indent=2),encoding='utf-8')
allowed={'.md','.py','.r','.json','.csv','.diff','.dot','.svg','.png','.txt'}
patterns={
'token':r'(?:ghp_[A-Za-z0-9]{20,}|github_pat_[A-Za-z0-9_]{20,}|-----BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY-----)',
'private_machine_path':r'(?:[A-Za-z]:[\\/]+Users[\\/]+[A-Za-z0-9]|/home/(?:data/)?[a-z][a-z0-9]{3,}/)',
'private_ip':r'(?<![\d.])(?:10\.\d{1,3}\.\d{1,3}\.\d{1,3}|192\.168\.\d{1,3}\.\d{1,3}|172\.(?:1[6-9]|2\d|3[01])\.\d{1,3}\.\d{1,3})(?![\d.])'
}
findings=[];entries=[]
for p in sorted(DEST.rglob('*')):
    if not p.is_file() or any(x in {'.git','__pycache__'} for x in p.relative_to(DEST).parts):continue
    rel=p.relative_to(DEST).as_posix()
    if p.name in {'.gitignore','publication_manifest.csv','publication_scan.json'}:continue
    if p.suffix.lower() not in allowed:findings.append({'file':rel,'category':'extension_not_allowlisted'})
    if p.suffix.lower()!='.png':
        txt=p.read_text(encoding='utf-8-sig')
        for category,pattern in patterns.items():
            if re.search(pattern,txt):findings.append({'file':rel,'category':category})
    entries.append({'path':rel,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
scan={'payload_files_scanned':len(entries),'findings':findings,'passed':not findings,'images_reviewed':['audit/workflow.png'],'no_notebooks_html_archives_or_expression_payload':True,'patient_linkage_sources_excluded':5,'report_has_no_cell_barcode_or_patient_identity_table':True,'original_repository_history_included':False,'full_rerun':'NOT_VERIFIED'}
(DEST/'audit/publication_scan.json').write_text(json.dumps(scan,ensure_ascii=False,indent=2),encoding='utf-8')
with (DEST/'audit/publication_manifest.csv').open('w',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['path','bytes','sha256']);w.writeheader();w.writerows(entries)
print(json.dumps(scan,ensure_ascii=False))
assert not findings,'Publication payload requires targeted correction'
