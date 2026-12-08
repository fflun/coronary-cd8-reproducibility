from common import *
import urllib.request,time,concurrent.futures
BASE='https://raw.githubusercontent.com/theislab/huCIRA/eb0b5b2633312f881de568066672b4b16dbd13ab/'
def fetch(item):
 name,url,limit=item;p=RUN/'sources'/name
 if p.exists():return {'file':name,'url':url,'status':'CACHED','sha256':sha(p)}
 started=time.time();partial=p.with_suffix(p.suffix+'.partial')
 rec={'file':name,'url':url,'start_unix':started,'limit_bytes':limit}
 try:
  req=urllib.request.Request(url,headers={'User-Agent':'C2-stimulus-method-reference/1.0'})
  with urllib.request.urlopen(req,timeout=30) as r,partial.open('wb') as f:
   rec['http_status']=r.status;rec['content_type']=r.headers.get('Content-Type');n=0
   while True:
    chunk=r.read(65536)
    if not chunk:break
    n+=len(chunk)
    if n>limit or time.time()-started>240:raise RuntimeError('Bounded reference download limit')
    f.write(chunk)
  partial.replace(p);rec.update(status='OK',bytes=n,sha256=sha(p))
 except Exception as e:rec.update(status='FAILED_NO_AUTORETRY',error=str(e))
 rec['elapsed_seconds']=time.time()-started;dump(RUN/'logs'/('fetch_'+name.replace('.','_')+'.json'),rec)
 return rec
if __name__=='__main__':
 items=[('hucira_enrichment_test.py',BASE+'src/hucira/tl/enrichment_test.py',1000000),('hucira_license.txt',BASE+'LICENSE',100000),('hucira_custom_ranking_test.py',BASE+'tests/test_custom_ranking.py',100000),('human_cytokine_dict_mini.csv','https://raw.githubusercontent.com/theislab/HumanCytokineDict/cc733cd/data/human_cytokine_dict_mini.csv',110*1024*1024)]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as p:
  for r in p.map(fetch,items):print(json.dumps(r,ensure_ascii=False),flush=True)
