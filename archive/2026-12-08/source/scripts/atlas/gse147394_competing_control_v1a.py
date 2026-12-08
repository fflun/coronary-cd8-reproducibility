"""Bounded environment/run controller; no alternate scientific method."""
import csv,gzip,hashlib,json,os,subprocess,sys,time,urllib.request,urllib.error,zipfile
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
TASK='HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01'
RUN=ROOT/'results/HUMAN_GSE253903_GSE147394_NONDEFINITION_COMPETING_COMPARISON_01_v1a/run01'
RS='C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe'
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,x):p.parent.mkdir(parents=True,exist_ok=True);p.write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def log(**x):
 with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(utc=now(),**x),ensure_ascii=False)+'\n')
def env():
 e=os.environ.copy()
 for k in list(e):
  if k in ('LANG','LANGUAGE') or k.startswith('LC_'):e.pop(k)
 e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',R_LIBS_USER=str(RUN/'R_library'));return e
def run_r(name,args):
 if (RUN/f'{name}.stdout').exists():
  base=name;i=2
  while (RUN/f'{base}.attempt{i:02}.stdout').exists():i+=1
  name=f'{base}.attempt{i:02}'
  log(event='engineering_resume',stage=name,reason='Preserved prior stage logs; see engineering_fixes.json for the specific fix; no scientific rule change')
 cmd=[RS,'--vanilla']+args; started=now()
 with (RUN/f'{name}.stdout').open('wb') as o,(RUN/f'{name}.stderr').open('wb') as e:
  p=subprocess.Popen(cmd,cwd=ROOT,env=env(),stdout=o,stderr=e)
  put(RUN/f'{name}.process.json',dict(pid=p.pid,started_utc=started,command=cmd,workers=1,internal_threads=1))
  rc=p.wait()
 put(RUN/f'{name}.exit.json',dict(exit_code=rc,started_utc=started,ended_utc=now(),command=cmd));log(stage=name,exit_code=rc)
 if rc:raise RuntimeError(f'{name} exit {rc}; inspect retained stdout/stderr; no automatic scientific rerun')
def fetch(url,name):
 p=RUN/'downloads'/name;stop=RUN/'network.STOP.json'
 if p.exists():return p
 if stop.exists():raise RuntimeError('Network STOP exists; no alternate retries')
 p.parent.mkdir(exist_ok=True)
 for attempt in (1,2):
  started=now()
  try:
   with urllib.request.urlopen(urllib.request.Request(url,headers={'User-Agent':'TaskEnvironmentPreparation/1.0'}),timeout=45) as r:
    b=r.read(30_000_001)
    if len(b)>30_000_000:raise ValueError('Bounded download size exceeded')
   p.write_bytes(b);log(event='download',url=url,attempt=attempt,started_utc=started,bytes=len(b),sha256=sha(p));return p
  except Exception as exc:
   log(event='network_failure',url=url,attempt=attempt,started_utc=started,error=repr(exc))
   if isinstance(exc,ValueError) or (isinstance(exc,urllib.error.HTTPError) and exc.code in (401,403,404)) or attempt==2:
    put(stop,dict(url=url,attempt=attempt,error=repr(exc)));raise
   time.sleep(60)
def dcf(p):
 text=gzip.decompress(p.read_bytes()).decode();out={}
 for block in text.split('\n\n'):
  x={};key=None
  for line in block.splitlines():
   if line.startswith((' ','\t')) and key:x[key]+=' '+line.strip()
   elif ': ' in line:key,val=line.split(': ',1);x[key]=val
  if 'Package' in x:out[x['Package']]=x
 return out
def prepare():
 if (RUN/'inputs_pre.json').exists():raise RuntimeError('Existing prepared run; inspect and resume explicit stage')
 RUN.mkdir(parents=True,exist_ok=True)
 f=ROOT/'results/tables'/f'{TASK}_design_freeze_v1a.json';a=json.loads(f.read_text(encoding='utf-8'))
 for k in ('taskbook','addendum','parent_design','v1_output_manifest'):
  r=a[k];assert sha(ROOT/r['path'])==r['sha256'],k
 parent=json.loads((ROOT/a['parent_design']['path']).read_text(encoding='utf-8'))
 rows=parent['inputs']+[a[k] for k in ('taskbook','addendum','parent_design')]+[dict(path=f.relative_to(ROOT).as_posix(),sha256=sha(f),bytes=f.stat().st_size)]
 unique={r['path'].replace('\\','/'):r for r in rows}
 for path,r in unique.items():assert sha(ROOT/path)==r['sha256'],path
 put(RUN/'inputs_pre.json',[dict(path=k,sha256=sha(ROOT/k),bytes=(ROOT/k).stat().st_size) for k in unique])
 for name in ('PROJECT_CURRENT.md','STATUS.md'):(RUN/(name+'.before')).write_bytes((ROOT/name).read_bytes())
 put(RUN/'authorization.json',dict(utc=now(),task=TASK,user='授权按原v1及v1a补充设计执行GSE147394非定义性竞争比较，完成后停止，不映射、不重筛候选。',scientific_rules='v1 + v1a unchanged',server_connections=0))
 (RUN/'R_library').mkdir(exist_ok=True)
 log(stage='PREPARE',status='PASS',input_count=len(unique),initial_environment='R4.6.1 available; edgeR absent; private dependencies required',initial_warning='Inherited LC_ALL=C.UTF-8 not supported; fixed LC_ALL=C before real R stages')
 print('PREPARE PASS',len(unique))
def install():
 bioc='https://bioconductor.org/packages/3.23/bioc/bin/windows/contrib/4.6/'
 cran='https://cloud.r-project.org/bin/windows/contrib/4.6/'
 bi=dcf(fetch(bioc+'PACKAGES.gz','bioc_PACKAGES.gz'));cr=dcf(fetch(cran+'PACKAGES.gz','cran_PACKAGES.gz'))
 packages=[]
 for name,repo,index in [('statmod',cran,cr),('locfit',cran,cr),('limma',bioc,bi),('edgeR',bioc,bi)]:
  meta=index[name];p=fetch(repo+name+'_'+meta['Version']+'.zip',name+'_'+meta['Version']+'.zip')
  if 'MD5sum' in meta:assert hashlib.md5(p.read_bytes()).hexdigest()==meta['MD5sum'],name
  with zipfile.ZipFile(p) as z:assert z.testzip() is None;assert name+'/DESCRIPTION' in z.namelist()
  packages.append(dict(package=name,path=str(p),version=meta['Version'],sha256=sha(p),metadata=meta,source=repo))
 put(RUN/'environment_packages.json',packages)
 expr='install.packages(c('+','.join(json.dumps(p['path'].replace('\\','/')) for p in packages)+'),repos=NULL,type="win.binary",lib='+json.dumps(str(RUN/'R_library').replace('\\','/'))+')'
 run_r('environment_install',['-e',expr]);print('INSTALL COMPLETE')
if __name__=='__main__':
 mode=sys.argv[1]
 if mode=='prepare':prepare()
 elif mode=='install':install()
 elif mode=='preflight':run_r('M0',[str(ROOT/'scripts/atlas/gse147394_competing_v1a.R'),'preflight',str(ROOT),str(RUN)])
 elif mode=='analysis':
  if (RUN/'numeric_complete.json').exists():raise RuntimeError('Numeric complete exists; do not repeat')
  run_r('analysis',[str(ROOT/'scripts/atlas/gse147394_competing_v1a.R'),'analysis',str(ROOT),str(RUN)])
