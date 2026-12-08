"""Independent exact-source and denominator checks; no biological recalculation."""
import csv,json,hashlib,shutil
from pathlib import Path
R=Path(__file__).resolve().parents[2];B=R/'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01'
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
p=B/'output_manifest.json';m=json.loads(p.read_text(encoding='utf-8'))
for r in m['files']:assert sha(R/r['path'])==r['sha256']
c=read(B/'cell_evidence.csv');expected={'C01':('GSM5956294','GSE198750::patient2',1,629),'C02':('GSM5956299','GSE198750::patient3',1,177),'C11':('P4RCAD','GSE317680::P4',1,6),'C12':('GSM5956298','GSE198750::patient3',2,170),'C13':('GSM5956298','GSE198750::patient3',2,170),'C16':('GSM5956291','GSE198750::patient1',1,641)}
assert len(c)==6 and {x['cell_label'] for x in c}==set(expected)
mapping={x['barcode']:x for x in read(B/'mapping_six_original.csv')}
for r in c:
    assert (r['sample'],r['patient_key'],int(r['sample_reference_label_n']),int(r['sample_CD8_N']))==expected[r['cell_label']]
    assert abs(float(r['sample_n_over_N'])-int(r['sample_reference_label_n'])/int(r['sample_CD8_N']))<1e-15
    for a,b in [('reference_support_raw','author_confidence'),('margin_raw','margin'),('cluster','cluster')]:assert r[a]==mapping[r['barcode']][b]
    assert r['legacy_membership']=='neither' and r['identity']=='NOT_UPGRADED'
    assert r['ADT'].startswith('UNKNOWN_NO_AUTHORIZED_ROUTE')
rna=read(B/'RNA_six_original.csv');pairs=read(B/'pairs_six_original.csv')
assert len(rna)==558 and len({(r['barcode'],r['gene']) for r in rna})==558
assert len(pairs)==48
assert all(r['counts']=='0' for r in rna if r['gene'] in ['TCF7','CCR7','SELL'])
assert all(r['counts']=='NA' and r['data']=='NA' for r in rna if r['gene'] in ['CXCL13','TRAV1-2'])
assert len([r for r in rna if r['gene'] in ['CXCL13','TRAV1-2']])==12
qc=read(B/'QC.csv');assert all(r['status']=='PASS' for r in qc)
for r in json.loads((B/'input_pre_post.json').read_text(encoding='utf-8')):
    if Path(r['path']).name not in ['PROJECT_CURRENT.md','AGENTS.md']:assert sha(R/r['path'])==r['sha256']
receipt=dict(status='VERIFIED',cells=6,unique_samples=5,patient_keys=4,patient_keys_are_not_independent_cross_study_replicate_claim=True,QC_pass=len(qc),all_available_values_original=True,actual_description_PID=13232,actual_description_exit_code=0,description_tool_chunk='b42987',metadata_recovery_PID=36696,metadata_recovery_exit_code=0,prior_admin_hash_validation_PID=16976,prior_exit_code=1,no_new_scoring=True,RDS_reads=0,network=0)
with (B/'verification_receipt.json').open('x',encoding='utf-8') as f:json.dump(receipt,f,ensure_ascii=False,indent=2)
shutil.copy2(p,B/'manifest_before_verification.json')
files=[x for x in B.rglob('*') if x.is_file() and x!=p]+[R/'scripts/governance/HUMAN_REFERENCE6_DESCRIBE_01_executor_v1.py',Path(__file__)]
assert len(files)==len(set(files))
m['files']=[dict(path=x.relative_to(R).as_posix(),bytes=x.stat().st_size,sha256=sha(x)) for x in sorted(files)]
with p.open('w',encoding='utf-8') as f:json.dump(m,f,ensure_ascii=False,indent=2)
for r in m['files']:assert sha(R/r['path'])==r['sha256']
print(json.dumps(dict(status='VERIFIED',files=len(files),QC_pass=len(qc),manifest_sha256=sha(p))))
