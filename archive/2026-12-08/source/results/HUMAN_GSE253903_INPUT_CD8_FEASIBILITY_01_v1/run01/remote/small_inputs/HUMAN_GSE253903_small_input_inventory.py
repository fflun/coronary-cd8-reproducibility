"""Finish independent small inputs; preserve incomplete matrices, never read expression values."""
import concurrent.futures, csv, gzip, hashlib, json, sys, time, urllib.request
from pathlib import Path

ROOT = Path(sys.argv[1]); OUT = Path.cwd(); DEST = ROOT / 'input/GSE253903'
rows = list(csv.DictReader((ROOT/'prepare/sample_design.csv').open()))

def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def small(url):
    url=url.replace('ftp://','https://',1); p=DEST/url.rsplit('/',1)[-1]
    r=dict(url=url,file=p.name,start=time.time(),kind='features' if 'features' in p.name else 'barcodes')
    try:
        complete=False
        if p.exists():
            try:
                with gzip.open(p,'rt') as f: lines=f.read().splitlines()
                complete=True; r['transport']='reused_existing_gzip_valid'
            except (EOFError,OSError) as e:
                q=p.with_name(p.name+'.incomplete_preserved'); assert not q.exists();p.rename(q)
                r['preserved_incomplete']=dict(file=q.name,bytes=q.stat().st_size,sha256=sha(q),error=str(e))
        if not complete:
            with urllib.request.urlopen(url,timeout=25) as response,p.open('xb') as f:
                r.update(http=response.status,expected_bytes=response.headers.get('Content-Length'))
                while True:
                    b=response.read(65536)
                    if not b:break
                    f.write(b)
                    if time.time()-r['start']>90:raise TimeoutError('Small-input 90-second limit; no automatic retry')
            if r['expected_bytes']:assert p.stat().st_size==int(r['expected_bytes'])
            with gzip.open(p,'rt') as f:lines=f.read().splitlines()
            r['transport']='downloaded_once'
        r.update(ok=True,bytes=p.stat().st_size,sha256=sha(p),gzip_integrity=True,n_lines=len(lines))
        if r['kind']=='barcodes':
            r.update(unique_barcodes=len(set(lines)),empty_barcodes=sum(not x for x in lines))
            assert len(set(lines))==len(lines) and all(lines),'Duplicate/empty barcode'
        else:
            parsed=[s.split('\t') for s in lines]; ids=[s[0] for s in parsed];symbols=[s[1] for s in parsed]
            r.update(column_counts=sorted(set(map(len,parsed))),unique_feature_ids=len(set(ids)),unique_original_symbols=len(set(symbols)),feature_types=sorted(set(s[2] for s in parsed if len(s)>2)))
    except Exception as e:r.update(ok=False,error=str(e),partial_bytes=p.stat().st_size if p.exists() else 0)
    r['end']=time.time();(OUT/(p.name+'.receipt.json')).write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True);return r

def matrix_inventory(row):
    u=next(u for u in row['file_urls'].split(';') if 'matrix.mtx' in u).replace('ftp://','https://',1)
    p=DEST/u.rsplit('/',1)[-1];r=dict(gsm=row['gsm'],url=u,file=p.name,complete=False,integrity='NOT_EVALUATED_INCOMPLETE_DOWNLOAD',expression_values_read=False)
    receipt=ROOT/'triples'/(p.name+'.receipt.json')
    if receipt.exists():
        rec=json.loads(receipt.read_text());r['download_receipt']=rec
        r['expected_bytes']=rec.get('content_length')
    if not r.get('expected_bytes'):
        try:
            with urllib.request.urlopen(urllib.request.Request(u,method='HEAD'),timeout=25) as resp:
                r.update(expected_bytes=resp.headers.get('Content-Length'),head_http=resp.status)
        except Exception as e:r['head_error']=str(e)
    if p.exists():
        r.update(actual_bytes=p.stat().st_size,partial_sha256=sha(p))
        # Read the MatrixMarket type/dimensions only, not entries or expression values.
        try:
            with gzip.open(p,'rt') as f:
                r['header']=f.readline().strip()
                line=f.readline()
                while line.startswith('%'):line=f.readline()
                dims=list(map(int,line.split()));assert len(dims)==3
                r.update(n_features_header=dims[0],n_barcodes_header=dims[1],nnz_header=dims[2],header_only=True)
        except Exception as e:r['header_error']=str(e)
        q=p.with_name(p.name+'.partial');assert not q.exists();p.rename(q);r['preserved_as']=q.name
    return r

if __name__=='__main__':
    urls=[u for row in rows for u in row['file_urls'].split(';') if 'matrix.mtx' not in u]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: smalls=list(ex.map(small,urls))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex: matrices=list(ex.map(matrix_inventory,rows))
    archive=dict(url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253903/suppl/GSE253903_RAW.tar')
    try:
        with urllib.request.urlopen(urllib.request.Request(archive['url'],method='HEAD'),timeout=25) as resp:
            archive.update(http=resp.status,expected_bytes=resp.headers.get('Content-Length'),last_modified=resp.headers.get('Last-Modified'))
    except Exception as e:archive['error']=str(e)
    for name,obj in [('small_input_manifest.json',smalls),('matrix_download_inventory.json',matrices),('manual_archive_source.json',archive)]:
        (OUT/name).write_text(json.dumps(obj,indent=2))
    summary=dict(status='SMALL_INPUT_AUDIT_COMPLETE' if all(r['ok'] for r in smalls) else 'SMALL_INPUT_PARTIAL',n_small_complete=sum(r['ok'] for r in smalls),n_small_required=24,expression_values_read=False,full_matrix_integrity='NOT_VERIFIED',real_QC='NOT_RUN',CD8_identification='NOT_RUN',workers=4)
    (OUT/'receipt.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary),flush=True)
