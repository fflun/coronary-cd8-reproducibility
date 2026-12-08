"""Bounded local official-source acquisition; preserves partials and receipts."""
import hashlib,json,sys,time,urllib.request
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/local_sources';OUT.mkdir(exist_ok=True)
urls={
 'speed_probe':'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8029nnn/GSM8029962/suppl/GSM8029962_RPE007_barcodes.tsv.gz',
 'paper':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC10978277/fullTextXML',
 'panel':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253902/suppl/GSE253902_Samples_ADT_barcodesequences.txt.gz',
 'archive':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253903/suppl/GSE253903_RAW.tar'}
key=sys.argv[1];url=urls[key];p=OUT/(url.rsplit('/',1)[-1] if key!='paper' else 'PMC10978277.xml');r=dict(url=url,path=str(p),start=time.time())
assert not p.exists(),'Do not repeat or overwrite existing source'
try:
 with urllib.request.urlopen(url,timeout=30) as response,p.open('xb') as f:
  r['headers']=dict(response.headers);r['http']=response.status
  while True:
   b=response.read(256*1024)
   if not b:break
   f.write(b)
   if time.time()-r['start']>(900 if key=='archive' else 60):raise TimeoutError('Bounded wall-time reached; partial preserved')
 r.update(ok=True,bytes=p.stat().st_size)
 with p.open('rb') as f:r['sha256']=hashlib.file_digest(f,'sha256').hexdigest()
except Exception as e:r.update(ok=False,error=str(e),partial_bytes=p.stat().st_size if p.exists() else 0)
finally:
 r.update(end=time.time(),seconds=time.time()-r['start']);(OUT/(key+'_receipt.json')).write_text(json.dumps(r,indent=2));print(json.dumps(r,indent=2))
