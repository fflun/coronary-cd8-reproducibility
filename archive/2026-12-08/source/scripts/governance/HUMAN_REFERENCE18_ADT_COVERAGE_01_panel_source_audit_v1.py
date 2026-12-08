"""Read only public feature-reference metadata, never expression or RDS."""
import csv, gzip, hashlib, io, json, time, urllib.request
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / 'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/controller_review_v1'
OUT.mkdir(parents=True, exist_ok=True)
URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE314nnn/GSE314596/suppl/GSE314596_TotalSeqA_Amgen.feature_ref.csv.gz'
DEST = OUT / 'GSE314596_TotalSeqA_Amgen.feature_ref.csv.gz'
receipts=[]
if not DEST.exists():
    for attempt in (1,2):
        start=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
        try:
            with urllib.request.urlopen(URL,timeout=25) as response:
                payload=response.read(131073)
                if len(payload)>131072: raise RuntimeError('Unexpectedly large metadata payload; stop')
            decoded=gzip.decompress(payload).decode('utf-8-sig')
            rows=list(csv.DictReader(io.StringIO(decoded)))
            if not rows: raise RuntimeError('No feature metadata rows')
            DEST.write_bytes(payload)
            receipts.append(dict(attempt=attempt,start_utc=start,end_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),url=URL,status='OK',bytes=len(payload),sha256=hashlib.sha256(payload).hexdigest()))
            break
        except Exception as exc:
            receipts.append(dict(attempt=attempt,start_utc=start,end_utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),url=URL,status='FAILED',error=repr(exc)))
        finally:
            (OUT/'public_panel_fetch_receipt.json').write_text(json.dumps(receipts,ensure_ascii=False,indent=2),encoding='utf-8')
else:
    print('Existing metadata reused, no fetch')
if not DEST.exists(): raise SystemExit('STOP: public feature metadata unavailable after bounded attempts')
text=gzip.decompress(DEST.read_bytes()).decode('utf-8-sig')
rows=list(csv.DictReader(io.StringIO(text)))
(OUT/'GSE314596_TotalSeqA_Amgen.feature_ref.csv').write_text(text,encoding='utf-8')
print(json.dumps({'n_rows':len(rows),'columns':list(rows[0]),'head':rows[:3]},ensure_ascii=False,indent=2))
print('TCF/TOX matches:',[r for r in rows if any(k in str(r).upper() for k in ['TCF1','TCF7','TOX'])])
