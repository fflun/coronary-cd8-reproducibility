from pathlib import Path
import sys,json,hashlib,time,shutil,platform
from datetime import datetime,timezone
import requests
sys.stdout.reconfigure(encoding='utf-8')
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1/R1'
def now():return datetime.now(timezone.utc).isoformat()
def log(x):
 with (D/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(time=now(),**x),ensure_ascii=False)+'\n')
def get(url,name,max_bytes=20000000):
 assert not (D/'receipts/NETWORK_STOP.json').exists(),'Network stop in force'
 p=D/'sources'/name;assert not p.exists(),'Source already acquired; reuse it'
 for attempt in [1,2]:
  start=now();error=None;status=None
  try:
   response=requests.get(url,timeout=(15,45),stream=True);status=response.status_code
   if status!=200:raise RuntimeError('HTTP_'+str(status))
   b=bytearray()
   for chunk in response.iter_content(1024*1024):
    b.extend(chunk)
    if len(b)>max_bytes:raise RuntimeError('SIZE_BOUND_EXCEEDED')
   p.write_bytes(b);rec=dict(url=url,file=name,bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),start=start,end=now(),attempt=attempt,status=status)
   log(rec);return p
  except Exception as e:
   error=type(e).__name__+': '+str(e);rec=dict(url=url,file=name,start=start,end=now(),attempt=attempt,status=status,error=error);log(rec)
   temporary=isinstance(e,(requests.Timeout,requests.ConnectionError)) or status in [408,429,500,502,503,504]
   if attempt==1 and temporary:log(dict(event='RETRY_WAIT',seconds=60));time.sleep(60);continue
   (D/'receipts/NETWORK_STOP.json').write_text(json.dumps(rec,indent=2));raise
if __name__=='__main__':
 if sys.argv[1]=='init':
  D.mkdir(exist_ok=False)
  for n in ['sources','receipts','tables','reports','code','administrative_before']:(D/n).mkdir()
  for n in ['PROJECT_CURRENT.md','AGENTS.md','STATUS.md']:shutil.copy2(ROOT/n,D/'administrative_before'/n)
  cfg=dict(task='HUMAN-CD8-GSE196943-VALIDATION-01',phase='R1',authorization='User: 继续准备; passed verbatim by parent 01a14ab6-71eb-7374-b8cf-81837632b02c',scope='Official existing atlas annotation acquisition, exact bridge and suitability only',workers=1,internal_threads=1,total_CPU=1,total_memory_budget_GiB=2,metadata_download_budget_MiB=512,retry='one retry after 60 seconds for temporary failure; explicit denial stops',no_QC=True,no_clustering=True,no_classifier_change=True,no_DE=True,no_GSEA=True,old_phase_no_rerun=True)
  (D/'receipts/CONFIG.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8');log(dict(event='R1_STARTED',**cfg))
 elif sys.argv[1]=='manifest':
  p=get('https://api.cellxgene.cziscience.com/curation/v1/collections/db70986c-7d91-49fe-a399-a4730be394ac','collection.json')
  x=json.loads(p.read_text());print(json.dumps(x,ensure_ascii=False,indent=2))
 elif sys.argv[1]=='github':
  p=get('https://api.github.com/repos/heiniglab/reproducibility-plaque-atlas/git/trees/main?recursive=1','github_tree.json');x=json.loads(p.read_text());print(json.dumps(dict(sha=x.get('sha'),files=[r['path'] for r in x.get('tree',[])]),indent=2))
