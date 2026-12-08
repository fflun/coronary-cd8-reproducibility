"""Authorized metadata-only collection. No expression, sequences, or clone values."""
from pathlib import Path
from datetime import datetime, timezone
from concurrent.futures import ThreadPoolExecutor
import csv, json, hashlib, urllib.request, urllib.error, os, subprocess

R=Path(__file__).resolve().parents[2]; O=R/'results/MA_ID_A1_v1/run01'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def now():return datetime.now(timezone.utc).isoformat()
def writecsv(p,rows,fields=None):
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
freeze=json.loads((R/'results/tables/MA-ID-A1_task_freeze_v1.json').read_text(encoding='utf-8'))
for k in ['taskbook','input_manifest','adjudication','design_script']:
    e=freeze[k]; assert sha(R/e['path'])==e['sha256']
inputs=json.loads((R/freeze['input_manifest']['path']).read_text(encoding='utf-8'))
for e in inputs:
    assert sha(R/e['path'])==e['sha256'],e['path']
assert not O.exists(),'Existing run: do not overwrite/relaunch'
for sub in ['tables','logs','source_cache']:(O/sub).mkdir(parents=True,exist_ok=False)
log=O/'logs/active.log'
def logline(t):
    with log.open('a',encoding='utf-8') as f:f.write(now()+' '+t+'\n')
logline('MA-ID-A1 START; USER AUTHORIZATION RECORDED; METADATA_ONLY; sources max_workers=2')
access=[]; source=[]
def add_access(path,role,fields,result='READ_OK',mode='METADATA_ONLY'):
    access.append(dict(path_or_url=str(path),allowed_role=role,fields=fields,read_type=mode,result=result,metadata_only=True,retry_reason=''))
def readcsv(rel,columns=None):
    p=R/rel
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if columns:
            assert set(columns)<=set(reader.fieldnames)
            rows=[{k:row[k] for k in columns} for row in reader]
        else:rows=list(reader)
    add_access(rel,'KEY_COLUMNS_ONLY' if columns else 'SOURCE_METADATA','|'.join(columns or reader.fieldnames))
    return rows
for e in inputs:
    e['pre_sha256']=sha(R/e['path']);e['pre_bytes']=(R/e['path']).stat().st_size
    if e['read_role']=='CONTROL' and e['path'].endswith('.md'):
        (R/e['path']).read_text(encoding='utf-8-sig');add_access(e['path'],'CONTROL','full document')
(O/'tables/input_pre_snapshot.json').write_text(json.dumps(inputs,ensure_ascii=False,indent=2),encoding='utf-8')
member=next(e for e in inputs if e['read_role']=='KEY_COLUMNS_ONLY')
rows=readcsv(member['path'],member['allowed_columns']);cd8=[x for x in rows if x['CD8_status']=='KEEP']
assert len(cd8)==1757 and len({x['cell_key'] for x in cd8})==1757
writecsv(O/'tables/permitted_CD8_key_projection.csv',cd8)
maps=readcsv('results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv')
features=readcsv('results/MA_L1_v1/run02/MA_L1_v1_feature_read_scope.csv')
units=readcsv('results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv')
for rel in ['results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv','results/MA_U1_v1/run01/MA_U1_v1_biological_membership.csv','results/MA_U1_v1/run01/MA_U1_v1_source_accession_publication_map.csv','results/tables/MA-U1_source_identifier_overlay_v1.csv']:
    readcsv(rel)
sm=readcsv('results/MA_U1_v1/run01/MA_U1_v1_source_manifest.csv')
# Only registered source-cache methods/metadata, never other listed numeric/metadata artifacts.
for x in sm:
    p=Path(x['path'])
    if 'source_cache' not in p.parts:continue
    if any(s['path']==str(p) for s in source):continue
    assert sha(p)==x['sha256']
    source.append(dict(source_id=x['source_id'],path=str(p),url=x['url'],bytes=p.stat().st_size,sha256=sha(p),access_date=x['access_date'],version='MA-U1 registered cache',status=x['content_status'],read_permission='METHODS_OR_DATABASE_METADATA'))
    # Content is reviewed in the inspection step, not assumed informative from HTTP 200.
add_access('project-root inventory','FILESYSTEM_METADATA','name|bytes|mtime',mode='LIST_STAT_ONLY')
inventory=[]
for base,dirs,files in os.walk(R):
    dirs[:]=[d for d in dirs if d not in ['.git','node_modules','.venv','MA_ID_A1_v1']]
    for name in files:
        rel=str((Path(base)/name).relative_to(R)).replace('\\','/')
        low=rel.lower()
        if not any(t in low for t in ['wang','21900735','ma_l1','gse251907','gse182950','gse97310','gse149069']):continue
        if not any(t in low for t in ['tcr','vdj','contig','clono','feature','barcode','readme','manifest','wang']):continue
        p=R/rel; st=p.stat()
        inventory.append(dict(path=rel,bytes=st.st_size,mtime_ns=st.st_mtime_ns,scope='LIST_STAT_ONLY',schema='NOT_READ_UNREGISTERED'))
writecsv(O/'tables/local_file_inventory.csv',inventory)
# Current remote process presence and single bounded project-root file inventory; no writes.
remote_root='/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1'
remote_cmd="hostname; uptime; ps -eo pid,args | awk '/MA_ID_A1|MA-ID-A1/ && !/awk|sshd|bash -c|sh -c/'; find "+remote_root+" -maxdepth 7 -type f \\( -iname '*vdj*' -o -iname '*tcr*' -o -iname '*contig*' -o -iname '*clono*' -o -iname '*wang*' -o -iname '*21900735*' -o -iname '*features.tsv*' \\) -printf '%p\\t%s\\t%TY-%Tm-%TdT%TH:%TM:%TS\\n'"
try:
    cp=subprocess.run(['ssh','-p','8061','-o','BatchMode=yes','-o','ConnectTimeout=15','-o','StrictHostKeyChecking=accept-new','t130627@biotrainee.cn',remote_cmd],capture_output=True,text=True,timeout=45,encoding='utf-8',errors='replace')
    (O/'logs/remote_metadata_inventory.txt').write_text(cp.stdout+'\nSTDERR\n'+cp.stderr,encoding='utf-8')
    add_access(remote_root,'REGISTERED_REMOTE_ROOT','hostname|load|relevant_processes|path|size|mtime',str(cp.returncode),'LIST_STAT_ONLY')
except Exception as exc:
    (O/'logs/remote_metadata_inventory.txt').write_text(type(exc).__name__+': '+str(exc),encoding='utf-8')
    add_access(remote_root,'REGISTERED_REMOTE_ROOT','list/stat','UNAVAILABLE','LIST_STAT_ONLY')
urls=[('Wang_figshare_live.json','https://api.figshare.com/v2/articles/21900735'),
      ('Wang_methods_live.xml','https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10448629/fullTextXML')]
for acc in ['GSE251907','GSE182950','GSE97310','GSE149069']:
    urls.append((acc+'_series_metadata.txt',f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=self&form=text&view=full'))
def fetch(item):
    name,url=item; out=O/'source_cache'/name
    try:
        req=urllib.request.Request(url,headers={'User-Agent':'MA-ID-A1 metadata audit/1.0'})
        with urllib.request.urlopen(req,timeout=35) as r:
            b=r.read(5_000_001);ctype=r.headers.get('Content-Type','')
        assert len(b)<=5_000_000,'metadata size cap exceeded'
        out.write_bytes(b)
        return dict(source_id=name,path=str(out.relative_to(R)),url=url,bytes=len(b),sha256=sha(out),access_date=now(),version='current official record; inspect body',status='FETCHED_PENDING_CONTENT_CHECK',read_permission='METHODS_OR_DATABASE_METADATA',content_type=ctype)
    except Exception as exc:
        out.with_suffix(out.suffix+'.error.txt').write_text(type(exc).__name__+': '+str(exc),encoding='utf-8')
        return dict(source_id=name,path='',url=url,bytes=0,sha256='',access_date=now(),version='unknown',status=type(exc).__name__+': '+str(exc),read_permission='METHODS_OR_DATABASE_METADATA',content_type='')
with ThreadPoolExecutor(max_workers=2) as pool: fetched=list(pool.map(fetch,urls))
for x in fetched:
    source.append(x);add_access(x['url'],'DIRECTED_OFFICIAL_METADATA_OR_METHODS','metadata/methods document',x['status'])
fields=['source_id','path','url','bytes','sha256','access_date','version','status','read_permission','content_type']
writecsv(O/'tables/source_manifest_collection.csv',[{k:x.get(k,'') for k in fields} for x in source],fields)
writecsv(O/'tables/read_scope_collection.csv',access)
logline('COLLECTION COMPLETE; no numeric VDJ/ADT/RNA reads; source content validation and synthesis pending')
print(json.dumps(dict(cd8_keys=len(cd8),local_inventory=len(inventory),cached_sources=len(source)-len(fetched),fetch_results=[(x['source_id'],x['status'],x['bytes']) for x in fetched]),ensure_ascii=False))
