"""Audit existing technical projections only; no network or molecular value analysis."""
from pathlib import Path
import csv, json, hashlib, collections, zipfile, ast
R=Path(__file__).resolve().parents[2]; O=R/'results/MA_ID_TCR_INPUT_01_v1/run01'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(name,ok):
    checks.append({'check':name,'pass':bool(ok)})
    assert ok,name
seal=json.loads((O/'execution_seal.json').read_text())
ck('manifest seal',sha(O/'output_manifest.csv')==seal['manifest_sha256'])
man=rows(O/'output_manifest.csv')
ck('29 artifacts bytes hash',len(man)==29 and all(Path(x['path']).stat().st_size==int(x['bytes']) and sha(Path(x['path']))==x['sha256'] for x in man))
ck('active sealed same',sha(O/'active.log')==sha(O/'sealed.log'))
post=rows(O/'input_pre_post.csv')
ck('15 controls plus payload execution integrity',len(post)==16 and all(x['pre_sha256']==x['post_sha256'] and x['pre_bytes']==x['post_bytes'] for x in post))
ck('current inputs match sealed post',all(sha(Path(x['path']))==x['post_sha256'] for x in post))
payload=R/'data/raw/MA_ID_TCR_INPUT_01/figshare_21900735_v2/contig_annotations.zip'
ck('payload exact',payload.stat().st_size==443469 and hashlib.md5(payload.read_bytes()).hexdigest()=='652a13ff813500da686c6cb4c66a6434' and sha(payload)=='54fd86109d809c3d1b0b7257606ff10782b61ebf007e834286b45d9380424aeb')
with zipfile.ZipFile(payload) as z: names=set(z.namelist()) # directory only; no record reads
inv=rows(O/'archive_member_inventory.csv')
ck('15 member directory closure',len(names)==15 and names=={x['member'] for x in inv})
ns=rows(O/'namespace_evidence.csv')
src={x['registered_unit_id']:x['source_library_namespace'] for x in rows(R/'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv') if x['cohort_id']=='Wang2023'}
ck('source namespace exact',len(ns)==6 and all(src[x['registered_unit_id']]==x['source_library_namespace'] for x in ns))
known={x['source_library_namespace']:x['archive_member'] for x in ns if x['namespace_status']=='RESOLVED_EXACT_FILENAME'}
ck('five members exact; S absent',len(known)==5 and all(m==n+'_contig_annotaions.csv' and m in names for n,m in known.items()) and 'S_Plaque_contig_annotaions.csv' not in names)
p=rows(O/'permitted_contig_projection.csv')
white={'barcode','contig_id','library_id','library','sample_id','sample','source_id','is_cell','high_confidence','productive','full_length','archive_member','member_row_number'}
ck('whitelist and 17077 records',len(p)==17077 and set(p[0])==white and len({(x['archive_member'],x['member_row_number']) for x in p})==17077)
counts=collections.Counter((x['archive_member'],x['barcode']) for x in p)
c=rows(O/'cell_key_crosswalk.csv')
w={x['cell_key']:x for x in rows(R/'results/MA_ID_A1_v1/run01/tables/permitted_CD8_key_projection.csv') if x['dataset']=='Wang2023'}
ck('566 closure and unchanged keys',len(c)==len(w)==566 and {x['cell_key'] for x in c}==set(w) and all(x['source_barcode']==w[x['cell_key']]['source_barcode'] and x['registered_unit_id']==w[x['cell_key']]['biological_unit'] for x in c))
for x in c:
    n=x['source_library_namespace']
    if n in known:
        ct=counts[(known[n],x['source_barcode'])]
        assert x['n_contig_records']==str(ct)
        assert x['mapping_status']==('MAPPED_EXACT' if ct else 'NO_EXACT_RECORD_TECHNICAL_ZERO')
    else:
        assert n=='S_Plaque' and x['n_contig_records']=='NA' and x['mapping_status']=='NOT_EVALUATED_NAMESPACE_UNRESOLVED'
ck('all cell exact joins and NA semantics',True)
totals=dict(collections.Counter(x['mapping_status'] for x in c))
ck('426 93 47',totals=={'MAPPED_EXACT':426,'NO_EXACT_RECORD_TECHNICAL_ZERO':93,'NOT_EVALUATED_NAMESPACE_UNRESOLVED':47})
cv=rows(O/'mapping_coverage_by_unit.csv')
for v in cv:
    subset=[x for x in c if x['registered_unit_id']==v['registered_unit_id']]
    assert len(subset)==int(v['n_Wang_CD8'])
    if v['source_library_namespace'] in known:
        assert int(v['n_mapped_unique_cells'])==sum(x['mapping_status']=='MAPPED_EXACT' for x in subset)
        assert int(v['n_no_exact_record'])==sum(x['mapping_status']=='NO_EXACT_RECORD_TECHNICAL_ZERO' for x in subset)
        assert int(v['n_matching_contig_records'])==sum(int(x['n_contig_records']) for x in subset)
    else:assert all(v[k]=='NA' for k in ['n_mapped_unique_cells','n_no_exact_record','n_ambiguous','n_matching_contig_records'])
ck('all six unit denominators and results',len(cv)==6)
long=rows(O/'technical_contig_cell_long.csv')
ck('961 contigs not cells',sum(x['mapping_status']=='MAPPED_EXACT' for x in long)==961 and len({x['cell_key'] for x in long})==566)
ck('paired biology NOT_EVALUABLE',all(x['paired_receptor_biological_coverage']=='NOT_EVALUABLE' for x in c))
qc=rows(O/'independent_qc.csv')
ck('669 technical assertions passed',len(qc)==669 and all(x['passed']=='True' for x in qc))
for path in (R/'scripts/governance').glob('MA_ID_TCR_INPUT_01_*v1.py'):ast.parse(path.read_text(encoding='utf-8-sig'))
ck('static parse only no task rerun',True)
result={'task':'MA-ID-TCR-INPUT-01','checks':checks,'mapping':totals,
        'verdict':'ACCEPTED / INPUT PARTIAL / MAPPING UNRESOLVED',
        'scope':'Existing evidence only; payload binary hash and ZIP directory, no molecular record analysis.',
        'downstream_authorized':False}
with (R/'results/tables/MA-ID-TCR-INPUT-01_controller_checks_v1.json').open('x',encoding='utf-8') as f:json.dump(result,f,indent=2)
print(json.dumps({'checks_passed':len(checks),'mapping':totals}))
