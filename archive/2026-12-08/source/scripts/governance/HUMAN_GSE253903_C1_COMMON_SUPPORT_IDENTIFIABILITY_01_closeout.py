"""Package completed diagnostics, separating administrative updates from frozen inputs."""
import csv,json,hashlib
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_GSE253903_C1_COMMON_SUPPORT_IDENTIFIABILITY_01_v1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def savecsv(p,rows):
    assert not p.exists(),p
    with p.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
old=read(OUT/'output_manifest.csv')
for r in old:
    p=Path(r['path']);assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],p
cfg=json.loads((OUT/'design_and_input_freeze.json').read_text(encoding='utf-8'))
rows=[]
for r in cfg['inputs']:
    p=Path(r['path']);same=sha(p)==r['sha256'];admin=r['name'] in ['project_current','status']
    assert same or admin,p
    rows.append(dict(name=r['name'],path=str(p),before_sha256=r['sha256'],current_sha256=sha(p),same=same,classification='AUTHORIZED_ADMINISTRATIVE_COMPLETION_UPDATE' if admin else 'FROZEN_INPUT_UNCHANGED'))
savecsv(OUT/'closeout_input_integrity.csv',rows)
q=read(OUT/'qc_checks.csv');assert all(r['pass']=='True' for r in q)
v=json.loads((OUT/'verification/verification_receipt.json').read_text());assert v['checks']==1119 and v['all_agree']
summary=read(OUT/'patient_support_summary.csv');final=[r for r in summary if r['layer']=='QSA6']
assert sum(int(r['AB_joint']) for r in final)==18 and sum(int(r['U_joint']) for r in final)==11
assert sum(r['operational_5_10_both_directions']=='True' for r in final)==0
assert sha(OUT/'execution.log')==sha(OUT/'execution.log.sealed')
receipt={'time_utc':datetime.now(timezone.utc).isoformat(),'original_manifest_verified':len(old),'execution_checks_passed':len(q),'alternate_formulation_checks':1119,'frozen_nonadministrative_inputs_unchanged':sum(r['same'] and r['classification']=='FROZEN_INPUT_UNCHANGED' for r in rows),'administrative_updates':2,'joint_support_AB_U':[18,11],'no_new_endpoint_model':True,'status':'FEASIBILITY_COMPLETE_NO_CONDITIONAL_ENDPOINT_MODEL'}
assert not (OUT/'closeout_receipt.json').exists()
(OUT/'closeout_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
report=ROOT/'reports/HUMAN-GSE253903-C1-COMMON-SUPPORT-IDENTIFIABILITY-01_completion_v1.md'
files=[p for p in OUT.rglob('*') if p.is_file()]+[report,ROOT/'scripts/governance/HUMAN_GSE253903_C1_COMMON_SUPPORT_IDENTIFIABILITY_01_verify.py',Path(__file__).resolve()]
savecsv(OUT/'delivery_manifest.csv',[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)])
print(json.dumps(receipt))
