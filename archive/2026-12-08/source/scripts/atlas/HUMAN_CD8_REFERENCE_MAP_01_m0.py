"""New task input lock, official naming snapshot and pinned package source staging."""
from pathlib import Path
import os,hashlib,json,datetime,urllib.request,tarfile,concurrent.futures
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def js(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
if __name__=='__main__':
 f=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_input_freeze_v1.json';task=ROOT/'reports/tasks/HUMAN-CD8-REFERENCE-MAP-01_executor_task_v1.md'
 assert f.stat().st_size==49746 and sha(f)=='1b38755c83c11369e69092fdfe1a5a3ab86b8a20daaeb54d84c4a36f9d816e6b'
 assert task.stat().st_size==18136 and sha(task)=='0c26c125c1fd9e208b6a49abc8ef784d83c5392f2a65688d11c484c80d278cf1'
 data=json.loads(f.read_text(encoding='utf-8'));assert len(data['inputs'])==160
 for x in data['inputs']:
  p=Path(x['path']);assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],x['path']
 RUN.mkdir(parents=True,exist_ok=False)
 for d in ['sources','preflight','input','mapping','tables','figures','logs']:(RUN/d).mkdir()
 js(RUN/'logs/initial_directory_error.json',dict(tool_chunk='4887fe',exit=1,error='FileNotFoundError: task parent directory did not yet exist',correction='mkdir parents=True; no source/run existed or was overwritten',scope='directory creation only before any data read beyond hash checks'))
 js(RUN/'input_pre.json',dict(utc=now(),inputs=data['inputs'],taskbook_sha256=sha(task),freeze_sha256=sha(f)))
 js(RUN/'logs/M0_start.json',dict(pid=os.getpid(),utc=now(),input_count=160,script_sha256=sha(Path(__file__)),project_RDS_reads=0,reference_RDS_reads=0,predictions_read=False))
 print('M0_INPUT_LOCK_COMPLETE',os.getpid(),flush=True)
 def fetch(spec):
  name,url=spec;p=RUN/'sources'/name
  with urllib.request.urlopen(url,timeout=90) as r,p.open('xb') as f:
   headers=dict(r.headers);total=0
   while True:
    b=r.read(1048576)
    if not b:break
    total+=len(b);assert total<150000000,'Source size bound';f.write(b)
  return dict(name=name,url=url,path=str(p),bytes=p.stat().st_size,sha256=sha(p),headers=headers,utc=now())
 specs=[('hgnc_complete_set.json','https://storage.googleapis.com/public-download-files/hgnc/json/json/hgnc_complete_set.json'),('ProjecTILs_pinned.tar.gz','https://codeload.github.com/carmonalab/ProjecTILs/tar.gz/1159e1778820180fd0233bbfc0d7f296e35bd25f')]
 with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:rows=list(pool.map(fetch,specs))
 js(RUN/'sources/download_manifest.json',rows)
 with tarfile.open(RUN/'sources/ProjecTILs_pinned.tar.gz') as tf:
  target=RUN/'sources/ProjecTILs_source';target.mkdir()
  tf.extractall(target,filter='data')
 print(json.dumps(rows,ensure_ascii=False),flush=True)
