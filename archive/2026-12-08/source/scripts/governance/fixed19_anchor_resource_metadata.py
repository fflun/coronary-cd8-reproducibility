"""Bounded metadata-only resource audit. Never opens expression matrices."""
from pathlib import Path
import csv, datetime, gzip, hashlib, json, time, urllib.request, urllib.error

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_FIXED19_INDEPENDENT_ANCHOR_RESOURCE_FIT_01_v1'
OUT.mkdir(exist_ok=True)
(OUT/'sources').mkdir(exist_ok=True)
LOG=OUT/'metadata_requests.jsonl'
def log(d):
    with LOG.open('a',encoding='utf-8') as f: f.write(json.dumps(d,ensure_ascii=False)+'\n')
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def fetch(acc):
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz'
    dest=OUT/'sources'/f'{acc}_family.soft.gz'
    if dest.exists():
        return dest,url
    for attempt in (1,2):
        start=datetime.datetime.now(datetime.timezone.utc).isoformat()
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'Research metadata audit; no expression download'}),timeout=40) as r:
                body=r.read(8*1024*1024+1)
                if len(body)>8*1024*1024: raise ValueError('metadata compressed size cap exceeded')
                if body[:2]!=b'\x1f\x8b': raise ValueError('not gzip metadata')
            with gzip.GzipFile(fileobj=__import__('io').BytesIO(body)) as f:
                raw=f.read(32*1024*1024+1)
            if len(raw)>32*1024*1024: raise ValueError('metadata decompressed size cap exceeded')
            dest.write_bytes(body)
            log(dict(start=start,end=datetime.datetime.now(datetime.timezone.utc).isoformat(),url=url,attempt=attempt,status='OK',bytes=len(body),sha256=sha(dest)))
            return dest,url
        except Exception as e:
            log(dict(start=start,end=datetime.datetime.now(datetime.timezone.utc).isoformat(),url=url,attempt=attempt,status='ERROR',error=str(e)))
            if isinstance(e,(ValueError,urllib.error.HTTPError)) or attempt==2:
                return None,url
            time.sleep(60)
    return None,url
def parse(path,acc):
    text=gzip.decompress(path.read_bytes()).decode('utf-8-sig')
    rows=[]; sample=None; series={}
    for line in text.splitlines():
        if line.startswith('^SAMPLE = '):
            if sample: rows.append(sample)
            sample={'accession':acc,'GSM':line.split(' = ',1)[1]}
        elif line.startswith('^'):
            if sample: rows.append(sample); sample=None
        elif line.startswith('!Sample_') and sample is not None and ' = ' in line:
            key,val=line.split(' = ',1);key=key[8:]
            if key in {'title','source_name_ch1','organism_ch1','characteristics_ch1','treatment_protocol_ch1','extract_protocol_ch1','data_processing','supplementary_file','relation','description'} or key.startswith('supplementary_file_'):
                sample[key]=sample.get(key,'')+(' || ' if key in sample else '')+val
        elif line.startswith('!Series_') and ' = ' in line:
            key,val=line.split(' = ',1)
            if key[8:] in {'title','summary','overall_design','supplementary_file','relation','pubmed_id','sample_id'}:
                series.setdefault(key[8:],[]).append(val)
    if sample: rows.append(sample)
    return rows,series
def csvwrite(path,rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,keys);w.writeheader();w.writerows(rows)

allrows=[]; meta=[]; source=[]
for acc in ('GSE147395','GSE126030','GSE196330','GSE289253'):
    if acc=='GSE289253':
        path=ROOT/f'results/HUMAN_ARTERY_SINGLECELL_INVENTORY_ROLE_AUDIT_01_v1/sources/{acc}_family.soft.gz'
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/soft/{acc}_family.soft.gz'
    else: path,url=fetch(acc)
    if path is None:
        meta.append({'accession':acc,'status':'SOURCE_UNAVAILABLE_NO_EXPRESSION_READ'});continue
    rows,s=parse(path,acc);allrows.extend(rows)
    meta.append({'accession':acc,'n_GSM_records':len(rows),'series':s})
    source.append({'accession':acc,'path':str(path),'url':url,'bytes':path.stat().st_size,'sha256':sha(path),'reused_local':acc=='GSE289253'})
csvwrite(OUT/'sample_metadata.csv',allrows)
csvwrite(OUT/'metadata_source_manifest.csv',source)
(OUT/'series_metadata.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({'GSM_rows':len(allrows),'series':[{k:v for k,v in m.items() if k!='series'} for m in meta],'expression_read':False},ensure_ascii=False))
