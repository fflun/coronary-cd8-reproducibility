"""Identity-only technical namespace mapping; consumes only permitted projection."""
from pathlib import Path,PurePosixPath
import csv,hashlib,json,collections,datetime,sys,shutil,importlib.util
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_TCR_INPUT_01_v1/run01'
spec=importlib.util.spec_from_file_location('stage',ROOT/'scripts/governance/MA_ID_TCR_INPUT_01_executor_v1.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
def read(p):return mod.rows(p)
checks=read(RUN/'stage_qc.csv')
def ck(n,b,d=''):
    checks.append(dict(check=n,passed=bool(b),detail=d));assert b,n
def write(r,n,fields=None):mod.write(r,n,fields)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
assert not (RUN/'cell_key_crosswalk.csv').exists(),'No rerun/overwrite'
meta=read(ROOT/'results/MA_ID_A1_v1/run01/tables/permitted_CD8_key_projection.csv')
ck('1757 unique permitted cell keys',len(meta)==1757 and len({r['cell_key'] for r in meta})==1757)
wang=[r for r in meta if r['dataset']=='Wang2023'];ck('Wang566',len(wang)==566)
source=[r for r in read(ROOT/'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv') if r['cohort_id']=='Wang2023']
ck('six namespaces unique',len(source)==6 and len({r['source_library_namespace'] for r in source})==6 and len({r['registered_unit_id'] for r in source})==6)
unit_ns={r['registered_unit_id']:r['source_library_namespace'] for r in source}
ck('Wang units exactly close',set(unit_ns)=={r['biological_unit'] for r in wang})
ck('430ATLO136plaque',sum('ATLO' in r['biological_unit'] for r in wang)==430 and sum('Plaque' in r['biological_unit'] for r in wang)==136)
ck('namespace barcode unique to cell',len({(r['biological_unit'],r['source_barcode']) for r in wang})==566)
proj=read(RUN/'permitted_contig_projection.csv');inv=read(RUN/'archive_member_inventory.csv');schema=read(RUN/'schema_inventory.csv')
ck('only permitted value columns',set(proj[0])==set(mod.ALLOW+mod.AUDIT))
ck('unique archive record provenance',len({(r['archive_member'],r['member_row_number']) for r in proj})==len(proj))
members={r['member'] for r in inv if r['schema_status']=='CSV_TSV_STREAM_CRC_VERIFIED'}
ck('canonical member paths unique',len({str(PurePosixPath(r['member'])) for r in inv})==len(inv))
nsrows=[];membermap={}
for unit,ns in unit_ns.items():
    # Exact literal filename convention observed in the publisher ZIP; no barcode transformation.
    expected=ns+'_contig_annotaions.csv';resolved=expected in members
    nsrows.append(dict(registered_unit_id=unit,source_library_namespace=ns,archive_member=expected if resolved else 'NA',namespace_status='RESOLVED_EXACT_FILENAME' if resolved else 'UNRESOLVED_NO_EXACT_MEMBER',source_table='results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv',source_locator='registered_unit_id='+unit,basis='Exact full filename equals frozen namespace + literal _contig_annotaions.csv; filename context only' if resolved else 'No member exactly matches frozen namespace; no alternative or overlap search',barcode_rule='IDENTITY_FULL_STRING_NO_SUFFIX_CHANGE',biological_pairing_coverage='NOT_EVALUABLE'))
    if resolved:membermap[expected]=(unit,ns)
fields_by_member=collections.defaultdict(set)
for r in schema:fields_by_member[r['archive_member']].add(r['field_name'])
ck('resolved members have barcode',all('barcode' in fields_by_member[m] for m in membermap))
index=collections.defaultdict(list)
missing_barcodes=collections.Counter()
for r in proj:
    if r['archive_member'] not in membermap:continue
    unit,ns=membermap[r['archive_member']]
    if r['barcode'] in ['','NA']:
        missing_barcodes[r['archive_member']]+=1;continue
    index[(ns,r['barcode'])].append(r)
cross=[];long=[]
nsmeta={r['registered_unit_id']:r for r in nsrows}
for r in wang:
    unit=r['biological_unit'];ns=unit_ns[unit];verified=nsmeta[unit]['namespace_status']=='RESOLVED_EXACT_FILENAME'
    matches=index.get((ns,r['source_barcode']),[]) if verified else None
    status='NOT_EVALUATED_NAMESPACE_UNRESOLVED' if matches is None else 'MAPPED_EXACT' if matches else 'NO_EXACT_RECORD_TECHNICAL_ZERO'
    base=dict(cell_key=r['cell_key'],source_barcode=r['source_barcode'],registered_unit_id=unit,source_library_namespace=ns,namespace_status=nsmeta[unit]['namespace_status'],mapping_status=status,n_contig_records='NA' if matches is None else len(matches),paired_receptor_biological_coverage='NOT_EVALUABLE')
    cross.append(base)
    if matches:
        for q in matches:long.append(dict(**base,archive_member=q['archive_member'],member_row_number=q['member_row_number'],contig_id=q['contig_id']))
    else:long.append(dict(**base,archive_member=nsmeta[unit]['archive_member'],member_row_number='NA',contig_id='NA'))
coverage=[]
for unit,ns in unit_ns.items():
    cc=[r for r in cross if r['registered_unit_id']==unit];verified=nsmeta[unit]['namespace_status']=='RESOLVED_EXACT_FILENAME'
    nmap=sum(r['mapping_status']=='MAPPED_EXACT' for r in cc)
    coverage.append(dict(registered_unit_id=unit,source_library_namespace=ns,n_Wang_CD8=len(cc),namespace_status=nsmeta[unit]['namespace_status'],n_mapped_unique_cells=nmap if verified else 'NA',n_no_exact_record=sum(r['mapping_status']=='NO_EXACT_RECORD_TECHNICAL_ZERO' for r in cc) if verified else 'NA',n_ambiguous=0 if verified else 'NA',n_not_evaluated=sum(r['mapping_status']=='NOT_EVALUATED_NAMESPACE_UNRESOLVED' for r in cc),mapped_fraction=nmap/len(cc) if verified else 'NA',n_matching_contig_records=sum(int(r['n_contig_records']) for r in cc) if verified else 'NA',n_unique_archive_namespace_barcodes=len([k for k in index if k[0]==ns]) if verified else 'NA',biological_paired_coverage='NOT_EVALUABLE'))
ck('crosswalk566 unique cell rows',len(cross)==566 and len({r['cell_key'] for r in cross})==566)
ck('crosswalk loss/gain zero',set(r['cell_key'] for r in cross)==set(r['cell_key'] for r in wang))
ck('unit denominator566',sum(r['n_Wang_CD8'] for r in coverage)==566)
ck('full barcode strings unchanged',all(r['source_barcode']==next(q['source_barcode'] for q in wang if q['cell_key']==r['cell_key']) for r in cross))
ck('one to many count closure',sum(r['mapping_status']=='MAPPED_EXACT' for r in long)==sum(int(r['n_contig_records']) for r in cross if r['n_contig_records']!='NA'))
ck('no quality filter in mapping',all(len(index[(r['source_library_namespace'],r['source_barcode'])])==r['n_contig_records'] for r in cross if r['mapping_status']=='MAPPED_EXACT'))
ck('unknown coverage remains NA',all(r['n_mapped_unique_cells']=='NA' for r in coverage if r['namespace_status']!='RESOLVED_EXACT_FILENAME'))
write(nsrows,'namespace_evidence.csv');write(cross,'cell_key_crosswalk.csv');write(long,'technical_contig_cell_long.csv');write(coverage,'mapping_coverage_by_unit.csv')
write([dict(resource='authorized ZIP payload',scope='binary acquisition + CRC; all row values transient CSV decoding only',retained_values='whitelist11 only',evidence='actual projection column whitelist check'),dict(resource='chain/V/D/J/C/CDR3/clonotype/reads/UMI',scope='field names only; no value analysis',retained_values='NONE',evidence='schema_inventory + executable projection whitelist; not global OS access proof'),dict(resource='1757 permitted metadata',scope='integrity only; Wang566 mapping',retained_values='cell_key/source_barcode/registered unit only in outputs',evidence='cell_key_crosswalk closure'),dict(resource='human/RDS/expression/ADT/state scores/13flag list',scope='NOT_READ_BY_TASK_CODE',retained_values='NONE',evidence='code read paths; scope declaration, not independent system-wide proof')],'read_scope.csv')
write([dict(parameter='python',value=sys.version),dict(parameter='execution',value='local serial; no server; no parallel benefit for443KB'),dict(parameter='CPU_budget',value=2),dict(parameter='memory_budget_GB',value=2),dict(parameter='barcode_transform',value='NONE'),dict(parameter='quality_filter',value='NONE'),dict(parameter='stage_code_sha256',value=sha(ROOT/'scripts/governance/MA_ID_TCR_INPUT_01_executor_v1.py')),dict(parameter='finish_code_sha256',value=sha(__file__))],'implementation_lock.csv')
pre=read(RUN/'input_pre.csv');post=[]
for r in pre:
    p=Path(r['path']);h=sha(p);sz=p.stat().st_size;unchanged=h==r['pre_sha256'] and sz==int(r['pre_bytes']);ck('post '+r['relative_path'],unchanged or r['relative_path']=='STATUS.md')
    post.append(dict(**r,post_bytes=sz,post_sha256=h,unchanged=unchanged,policy='ADMINISTRATIVE_SNAPSHOT' if r['relative_path']=='STATUS.md' else 'FROZEN'))
acq=read(RUN/'acquisition_manifest.csv')[0];ck('payload post SHA256',sha(mod.PAYLOAD)==acq['sha256'])
post.append(dict(path=str(mod.PAYLOAD),relative_path=mod.PAYLOAD.relative_to(ROOT).as_posix(),expected_bytes=443469,expected_sha256='FIRST_ACQUISITION',pre_bytes=443469,pre_sha256=acq['sha256'],post_bytes=mod.PAYLOAD.stat().st_size,post_sha256=sha(mod.PAYLOAD),unchanged=True,policy='NEW_AUTHORIZED_PAYLOAD_PRE_IS_ACQUISITION'))
write(post,'input_pre_post.csv');write(checks,'qc_checks.csv')
mod.log('M3 complete: exact namespace and barcode only; all566 retained; S_Plaque not evaluated; no biological analysis')
counts=collections.Counter(r['mapping_status'] for r in cross)
print(json.dumps(dict(proposed_status='INPUT PARTIAL / MAPPING UNRESOLVED',projection_rows=len(proj),mapping_counts=counts,coverage=coverage),ensure_ascii=False))
