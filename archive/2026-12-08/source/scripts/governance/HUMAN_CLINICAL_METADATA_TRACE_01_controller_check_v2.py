"""Correct Controller-only evidence-scope assertion; reuse immutable passed checks."""
import csv
import hashlib
import json
from pathlib import Path
import re

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01'
REVIEW=ROOT/'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/controller_review_v1'
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
v1=REVIEW/'controller_check_v1.json'
result=json.loads(v1.read_text(encoding='utf-8'))
assert [r['check'] for r in result['checks'] if not r['passed']]==['new_confirmed_source_is_only_GEO_link']
manifest=ROOT/'results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_output_manifest_v1.json'
assert sha(manifest)==result['final_manifest_sha256']
assert sha(ROOT/'STATUS.md')=='0484c2eaa8bb473dbcf5e3b50deb557b2f01226b0596d4b67a68769e9a23c5d0'
for item in json.loads(manifest.read_text(encoding='utf-8'))['files']:
    p=ROOT/item['path'];assert p.stat().st_size==item['bytes'] and sha(p)==item['sha256']
checks=[r for r in result['checks'] if r['passed']]
def ck(name,value,detail=None):checks.append(dict(check=name,passed=bool(value),detail=detail))
gsm={}
for block in re.split(r'(?m)^\^SAMPLE = ',(RUN/'sources/S02.payload').read_text(encoding='utf-8'))[1:]:
    accession=block.splitlines()[0].strip()
    title=re.search(r'(?m)^!Sample_title = (.+)$',block)
    tissue=re.search(r'(?m)^!Sample_source_name_ch1 = (.+)$',block)
    if title and tissue:gsm[accession]={'title':title.group(1).strip(),'tissue':tissue.group(1).strip()}
ev=rows(RUN/'tables/clinical_field_evidence.csv')
allowed={'geo_gex_accession','geo_adt_accession','tissue_general','technical_replicate_relation'}
new=[r for r in ev if r['evidence_grade'] in ('CONFIRMED_EXPLICIT','CONFIRMED_EXACT_LINK') and r['source_id'].startswith('S')]
ck('official_confirmed_fields_not_new_patient_condition',len(new)==100 and all(r['source_id']=='S02' and r['field_name'] in allowed for r in new))
side={r['sample_key']:r for r in rows(RUN/'tables/sample_clinical_sidecar.csv')}
for r in new:
    s=side[r['sample_key']]; a=s['geo_gex_accession']; b=s['geo_adt_accession']; sid=s['sample_id']
    ok=(gsm[a]['title']==f'CITE-seq, {sid}, GEX' and gsm[b]['title']==f'CITE-seq, {sid}, ADT')
    if r['field_name']=='tissue_general':ok=ok and r['proposed_value']==gsm[a]['tissue']==gsm[b]['tissue']=='human coronary artery'
    if r['field_name']=='technical_replicate_relation':ok=ok and r['proposed_value']=='GEX_ADT_MODALITY_RECORD_PAIR_NOT_INDEPENDENT_DONORS'
    ck('new_source_value:'+r['sample_key']+':'+r['field_name'],ok)
old=rows(ROOT/'results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/tables/reference18_provenance.csv')
cur=rows(RUN/'tables/reference18_clinical_provenance.csv')
ck('all_old18_fields_rowwise_preserved',len(old)==len(cur)==18 and all(all(a[k]==b[k] for k in a) for a,b in zip(old,cur)))
ck('all_sidecar_permissions_false',all(all(r[c].lower()=='false' for c in ('disease_test_authorized','pseudobulk_authorized','target_identity_upgraded')) for r in side.values()))
result.update(status='PASS' if all(r['passed'] for r in checks) else 'RETURN',checks=checks,
    reused_check_receipt={'path':v1.relative_to(ROOT).as_posix(),'sha256':sha(v1),'scope':'Passed v1 checks reused after final artifact/STATUS revalidation; only Controller overly narrow assertion corrected'},
    controller_correction='v1 erroneously allowed only GSM accession fields; official paired-modality titles and general coronary tissue are also directly supported, not new donor/clinical claims. No executor changes.',
    failed_check_history_preserved=True)
with (REVIEW/'controller_check_v2.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({'status':result['status'],'checks':len(checks),'failed':[r for r in checks if not r['passed']]},ensure_ascii=False))
raise SystemExit(0 if result['status']=='PASS' else 1)
