"""Bounded public source retrieval and static search; never reads expression/RDS."""
import csv, hashlib, io, json, re, time, urllib.request, urllib.error, zipfile
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path('results/GSE328800_HF_PATIENT_REVIEW_20261015')
ROOT.mkdir(parents=True, exist_ok=True)
LOG=ROOT/'source_requests.jsonl'
COMMIT='c325f85919369f280d66c7f01f42a9934a801efb'
URL=f'https://api.github.com/repos/jamrute/CAD-scV2E2G/zipball/{COMMIT}'
def note(**kw):
    with LOG.open('a',encoding='utf-8') as f:
        f.write(json.dumps({'time':datetime.now(timezone.utc).isoformat(),**kw})+'\n')
archive=ROOT/'author_code_fixed_commit.zip'
if not archive.exists():
    for attempt in (1,2):
        note(event='start',url=URL,attempt=attempt)
        try:
            req=urllib.request.Request(URL,headers={'User-Agent':'metadata-only-research-review'})
            with urllib.request.urlopen(req,timeout=45) as response:
                payload=response.read(10_000_001)
                if len(payload)>10_000_000: raise ValueError('Archive exceeds metadata/code size bound')
                archive.write_bytes(payload)
                note(event='success',status=response.status,bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest())
            break
        except urllib.error.HTTPError as e:
            note(event='http_error',code=e.code,attempt=attempt)
            raise
        except (urllib.error.URLError,TimeoutError) as e:
            note(event='connection_error',error=str(e),attempt=attempt)
            if attempt==2: raise
            note(event='sole_retry_after_60_seconds'); time.sleep(60)
else: note(event='reuse_existing_archive',bytes=archive.stat().st_size)

pattern=re.compile(r'\bHF\b|\bNICM\b|\bICM\b|ischemi|etiolog|clinical|demograph|T1055|T1133|T1149|T1106|T1182|supplementary.?table.?1',re.I)
rows=[]; inventory=[]
with zipfile.ZipFile(archive) as z:
    for info in z.infolist():
        if info.is_dir(): continue
        relative=info.filename.split('/',1)[-1]
        if info.file_size>500_000: raise ValueError(f'Unexpected large non-code file: {relative}')
        data=z.read(info)
        try: txt=data.decode('utf-8')
        except UnicodeDecodeError:
            inventory.append({'file':relative,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'searched':False}); continue
        inventory.append({'file':relative,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest(),'searched':True})
        for i,line in enumerate(txt.splitlines(),1):
            if pattern.search(line): rows.append({'file':relative,'line':i,'text':line[:2500]})
        if relative in ['docs/STATUS.md','resources/README.md','CITATION.cff','04_hic/04_qc_and_comparisons/HiC_meta_comparisons.Rmd','02_qtl_discovery/04_rasqual_inputs/6_generate_cvrt_matrix.R']:
            (ROOT/relative.replace('/','__')).write_bytes(data)
for name,data in [('code_inventory.csv',inventory),('code_keyword_hits.csv',rows)]:
    with (ROOT/name).open('w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]) if data else ['file','line','text']);w.writeheader();w.writerows(data)
note(event='static_search_complete',files=len(inventory),hits=len(rows),expression_read=False,author_code_executed=False)
print(json.dumps({'files':len(inventory),'hits':len(rows),'archive_bytes':archive.stat().st_size}))
