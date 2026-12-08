"""Frozen technical input task. Values retained ONLY through the explicit whitelist."""
from pathlib import Path,PurePosixPath
import csv,json,hashlib,urllib.request,datetime,zipfile,stat,io,sys,collections,shutil
ROOT=Path(__file__).resolve().parents[2]
TASK='MA-ID-TCR-INPUT-01';RUN=ROOT/'results/MA_ID_TCR_INPUT_01_v1/run01'
PAYLOAD=ROOT/'data/raw/MA_ID_TCR_INPUT_01/figshare_21900735_v2/contig_annotations.zip'
URL='https://ndownloader.figshare.com/files/38847804'
ALLOW=['barcode','contig_id','library_id','library','sample_id','sample','source_id','is_cell','high_confidence','productive','full_length']
AUDIT=['archive_member','member_row_number'];FLAGS=['is_cell','high_confidence','productive','full_length']
CHECKS=[]
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def write(rows,name,fields=None):
    rows=list(rows);fields=fields or (list(rows[0]) if rows else [])
    with (RUN/name).open('x',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(rows)
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def log(s):
    with (RUN/'active.log').open('a',encoding='utf-8') as f:f.write(now()+' '+s+'\n')
    print(s,flush=True)
def ck(name,b,detail=''):
    CHECKS.append(dict(check=name,passed=bool(b),detail=str(detail)))
    if not b:raise RuntimeError(name)
def normalized(h):return h.lstrip('\ufeff').strip().lower()
def safe_member(i):
    path=i.filename.replace('\\','/');p=PurePosixPath(path)
    return not(p.is_absolute() or '..' in p.parts or ':' in p.parts[0] or stat.S_ISLNK(i.external_attr>>16))

def stage():
    assert not RUN.exists(),'Run already exists; no overwrite'
    freeze_path=ROOT/'results/tables/MA-ID-TCR-INPUT-01_task_freeze_v1.json'
    freeze=json.loads(freeze_path.read_text(encoding='utf-8-sig'))
    for k in ['taskbook','input_manifest','seal_script']:
        r=freeze[k];p=ROOT/r['path'];assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
    man=json.loads((ROOT/freeze['input_manifest']['path']).read_text(encoding='utf-8-sig'))
    inputs=man['inputs']+[freeze[k] for k in ['taskbook','input_manifest','seal_script']]
    inputs.append(dict(path=freeze_path.relative_to(ROOT).as_posix(),bytes=freeze_path.stat().st_size,sha256=sha(freeze_path)))
    for r in inputs:
        p=ROOT/r['path']
        if r['path']!='STATUS.md':assert p.stat().st_size==r['bytes'] and sha(p)==r['sha256'],r['path']
    RUN.mkdir(parents=True);(RUN/'logs').mkdir()
    log('Explicit user execution authorization received; local serial, CPU<=2, memory<=2GB. No server task.')
    pre=[dict(path=str(ROOT/r['path']),relative_path=r['path'],expected_bytes=r['bytes'],expected_sha256=r['sha256'],pre_bytes=(ROOT/r['path']).stat().st_size,pre_sha256=sha(ROOT/r['path'])) for r in inputs]
    write(pre,'input_pre.csv')
    ck('15 frozen/control inputs',len(pre)==15)
    for r in pre:ck('frozen '+r['relative_path'],r['relative_path']=='STATUS.md' or r['pre_sha256']==r['expected_sha256'])
    acquisitions=[]
    if PAYLOAD.exists():
        data=PAYLOAD.read_bytes();acquisitions.append(dict(utc=now(),attempt=0,http_status='REUSED_NO_HTTP',requested_url=URL,final_url='REUSED_LOCAL',bytes=len(data),md5=hashlib.md5(data).hexdigest(),sha256=hashlib.sha256(data).hexdigest(),path=str(PAYLOAD)))
    else:
        data=None
        for attempt in range(1,4):
            try:
                with urllib.request.urlopen(urllib.request.Request(URL,headers={'User-Agent':'MA-ID-TCR-INPUT-01 scoped acquisition'}),timeout=45) as response:
                    data=response.read(443470);http=response.status;final=response.url
                acquisitions.append(dict(utc=now(),attempt=attempt,http_status=http,requested_url=URL,final_url=final,bytes=len(data),md5=hashlib.md5(data).hexdigest(),sha256=hashlib.sha256(data).hexdigest(),path=str(PAYLOAD)))
                break
            except Exception as e:
                log(f'Acquisition attempt{attempt} failed: {type(e).__name__}; no response/record payload printed')
                if attempt==3:raise
    write(acquisitions,'acquisition_manifest.csv')
    ck('exact publisher size',len(data)==443469)
    ck('publisher MD5 matches measured bytes',hashlib.md5(data).hexdigest()=='652a13ff813500da686c6cb4c66a6434')
    if not PAYLOAD.exists():
        PAYLOAD.parent.mkdir(parents=True,exist_ok=True)
        with PAYLOAD.open('xb') as f:f.write(data)
    log('Exact authorized payload acquired; measured size/MD5 closed; SHA256 recorded')
    inventories=[];schemas=[];headers=[];projection=[];qualities=[]
    with zipfile.ZipFile(PAYLOAD) as z:
        infos=z.infolist();ck('member limit<=1000',len(infos)<=1000)
        paths=[i.filename.replace('\\','/') for i in infos]
        ck('no duplicate member paths',len(paths)==len(set(paths)))
        ck('safe paths no absolute traversal symlink',all(safe_member(i) for i in infos))
        ck('single member<=50MB',all(i.file_size<=50*1024**2 for i in infos))
        ck('total expanded<=100MB',sum(i.file_size for i in infos)<=100*1024**2)
        for info in infos:
            member=info.filename;extension=PurePosixPath(member).suffix.lower();parse=not info.is_dir() and extension in ['.csv','.tsv']
            inventories.append(dict(member=member,bytes_uncompressed=info.file_size,bytes_compressed=info.compress_size,crc32=f'{info.CRC:08x}',is_directory=info.is_dir(),action='STREAM_WHITELIST_PROJECTION' if parse else 'INVENTORY_ONLY',schema_status='PENDING' if parse else 'DIRECTORY' if info.is_dir() else 'UNSUPPORTED_FORMAT_NOT_PARSED'))
            if not parse:continue
            member_rows=[]
            with z.open(info) as binary:
                with io.TextIOWrapper(binary,encoding='utf-8',newline='') as txt:
                    reader=csv.reader(txt,delimiter='\t' if extension=='.tsv' else ',');original=next(reader);norm=[normalized(h) for h in original]
                    ck('normalized header uniqueness '+member,len(norm)==len(set(norm)))
                    for old,new in zip(original,norm):
                        headers.append(dict(archive_member=member,original_header=old,normalized_header=new,normalization='BOM_lstrip_whitespace_strip_lower_only',changed=old!=new))
                        schemas.append(dict(archive_member=member,field_name=new,value_access='WHITELIST_PROJECTION' if new in ALLOW else 'HEADER_PRESENCE_ONLY_NO_VALUE_ANALYSIS'))
                    allowed_indices=[(i,h) for i,h in enumerate(norm) if h in ALLOW]
                    for row_number,rawrow in enumerate(reader,2):
                        # CSV decoding sees a transient complete record. Keep only approved positions immediately.
                        field_count=len(rawrow);selected={h:rawrow[i] for i,h in allowed_indices if i<field_count};del rawrow
                        ck_row=field_count==len(norm)
                        if not ck_row:raise RuntimeError('CSV row width mismatch; payload suppressed')
                        item={h:selected.get(h,'NA') for h in ALLOW};item.update(archive_member=member,member_row_number=row_number);member_rows.append(item)
            projection.extend(member_rows)
            for flag in FLAGS:
                present=flag in norm;values=collections.Counter(r[flag] for r in member_rows) if present else {}
                if not present:qualities.append(dict(archive_member=member,field=flag,field_present=False,n_rows=len(member_rows),missing_count=len(member_rows),value='NOT_MEASURED',value_count=len(member_rows),use='AVAILABILITY_ONLY_NOT_FILTER'))
                else:
                    missing=sum(n for v,n in values.items() if v=='' or v.upper() in ['NA','N/A','NAN','NULL','NONE'])
                    for v,n in sorted(values.items()):qualities.append(dict(archive_member=member,field=flag,field_present=True,n_rows=len(member_rows),missing_count=missing,value=v,value_count=n,use='AVAILABILITY_ONLY_NOT_FILTER'))
            inventories[-1]['schema_status']='CSV_TSV_STREAM_CRC_VERIFIED'
            log(f'Parsed whitelist projection: {member}; rows={len(member_rows)}; unapproved field values not retained')
    write(inventories,'archive_member_inventory.csv');write(schemas,'schema_inventory.csv');write(headers,'header_normalization.csv')
    write(projection,'permitted_contig_projection.csv',ALLOW+AUDIT);write(qualities,'quality_field_availability.csv')
    ck('projection columns whitelist only',set(rows(RUN/'permitted_contig_projection.csv')[0])==set(ALLOW+AUDIT) if projection else True)
    write(CHECKS,'stage_qc.csv')
    log('M1/M2 complete; pause within task for exact namespace source review; no biological field analysis')
if __name__=='__main__':
    try:stage()
    except Exception as e:
        if RUN.exists():
            log('RETURN / INPUT OR SCOPE CONFLICT: '+type(e).__name__+'; no record payload printed')
            if not (RUN/'failure_stage.json').exists():(RUN/'failure_stage.json').write_text(json.dumps(dict(error_type=type(e).__name__,checks=CHECKS)),encoding='utf-8')
        raise SystemExit(1)
