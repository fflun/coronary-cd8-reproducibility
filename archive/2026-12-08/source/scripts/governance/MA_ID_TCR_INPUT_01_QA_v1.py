"""Read-only independent exact-join/count verification of whitelisted projection."""
from pathlib import Path
import csv,collections,hashlib,importlib.util,json,zipfile
R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_TCR_INPUT_01_v1/run01'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
tests=[]
def ck(n,b):tests.append(dict(check=n,passed=bool(b)));assert b,n
spec=importlib.util.spec_from_file_location('execmodule',R/'scripts/governance/MA_ID_TCR_INPUT_01_executor_v1.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
for s,valid in [('normal.csv',True),('../bad.csv',False),('/bad.csv',False),('C:/bad.csv',False),('a/../../bad.csv',False)]:ck('path fixture '+s,m.safe_member(zipfile.ZipInfo(s))==valid)
zi=zipfile.ZipInfo('link');zi.external_attr=0o120777<<16;ck('symlink rejection fixture',not m.safe_member(zi))
ck('header collision detectable',len(set(map(m.normalized,[' barcode ','BARCODE'])))==1)
p=rows(O/'permitted_contig_projection.csv');c=rows(O/'cell_key_crosswalk.csv');ns=rows(O/'namespace_evidence.csv');cov=rows(O/'mapping_coverage_by_unit.csv')
ck('projection only11white+2audit',set(p[0])==set(m.ALLOW+m.AUDIT))
ck('17077 projected records',len(p)==17077)
namespace_by_member={r['archive_member']:r['source_library_namespace'] for r in ns if r['namespace_status']=='RESOLVED_EXACT_FILENAME'}
cnt=collections.Counter((namespace_by_member[r['archive_member']],r['barcode']) for r in p if r['archive_member'] in namespace_by_member)
ck('five exact namespace filenames',len(namespace_by_member)==5 and all(member==ns+'_contig_annotaions.csv' for member,ns in namespace_by_member.items()))
for row in c:
    known=row['namespace_status']=='RESOLVED_EXACT_FILENAME'
    if known:ck('full-string join '+row['cell_key'],int(row['n_contig_records'])==cnt[(row['source_library_namespace'],row['source_barcode'])])
    else:ck('unknown not zero '+row['cell_key'],row['n_contig_records']=='NA' and row['mapping_status']=='NOT_EVALUATED_NAMESPACE_UNRESOLVED')
ck('566dedup',len(c)==566 and len({r['cell_key'] for r in c})==566)
for row in cov:
    subset=[r for r in c if r['registered_unit_id']==row['registered_unit_id']]
    ck('unit denominator '+row['registered_unit_id'],len(subset)==int(row['n_Wang_CD8']))
    if row['namespace_status']=='RESOLVED_EXACT_FILENAME':
        ck('unit mapped '+row['registered_unit_id'],sum(int(r['n_contig_records'])>0 for r in subset)==int(row['n_mapped_unique_cells']))
        ck('unit contig rows '+row['registered_unit_id'],sum(int(r['n_contig_records']) for r in subset)==int(row['n_matching_contig_records']))
ql=rows(O/'quality_field_availability.csv')
for key,group in __import__('itertools').groupby(sorted(ql,key=lambda r:(r['archive_member'],r['field'])),key=lambda r:(r['archive_member'],r['field'])):
    group=list(group);expected=collections.Counter(r[key[1]] for r in p if r['archive_member']==key[0]);observed={r['value']:int(r['value_count']) for r in group}
    ck('quality availability only '+str(key),dict(expected)==observed)
for r in rows(O/'input_pre_post.csv'):
    ck('post input '+r['relative_path'],hashlib.sha256(Path(r['path']).read_bytes()).hexdigest()==r['post_sha256'])
with (O/'independent_qc.csv').open('x',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=['check','passed']);w.writeheader();w.writerows(tests)
print(json.dumps(dict(checks=len(tests),passed=all(r['passed'] for r in tests),mapping=collections.Counter(r['mapping_status'] for r in c))))
