"""Bounded KEGG-only continuation. No expression reads, DE or GO calls."""
import sys,json,csv,hashlib,datetime,time,urllib.request,urllib.error,subprocess,base64
from pathlib import Path
import HUMAN_CD8_LUO_KEGG_transport as transport
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01'
OLD=ROOT/'results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01/remote'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_kegg_resume_20261022/run01'
PARENT='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01_v1/run01'
transport.RUN=RUN
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def writej(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def setup():
 assert not RUN.exists(),'Existing recovery: inspect instead of restarting'
 manifest=ROOT/'results/tables/HUMAN_CD8_LUO_TARGET_FUNCTION_COMPARISON_01/output_manifest.csv'
 rows=list(csv.DictReader(manifest.open(encoding='utf-8-sig')))
 for r in rows:
  if r['scope']=='administrative_snapshot':continue
  p=ROOT/r['path'];assert p.stat().st_size==int(r['bytes']) and sha(p)==r['sha256'],str(p)
 RUN.mkdir(parents=True);(RUN/'resources').mkdir();(RUN/'inputs').mkdir()
 paths=[ROOT/r['path'] for r in rows if r['scope']!='administrative_snapshot']+[manifest,ROOT/'reports/tasks/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_executor_task.md',ROOT/'reports/tasks/HUMAN-CD8-LUO-TARGET-FUNCTION-COMPARISON-01_freeze_v1.json']
 writej(RUN/'input_preservation_pre.json',[{'path':str(p.relative_to(ROOT)),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(set(paths))])
 for n in ['main_ID_mapping.csv','main_DE_ID_selection.csv','DE_10_vs_rest.csv']:
  (RUN/'inputs'/n).write_bytes((OLD/n).read_bytes())
 writej(RUN/'authorization_and_parameters.json',{'authorized':True,'time':now(),'scope':'Resume original KEGG only; current user permits Edge fallback; preserve DE GO and all frozen memberships','parent':PARENT,'method':'clusterProfiler::enrichKEGG','organism':'hsa','keyType':'kegg','directions':['up','down'],'universe':'Original finite-p tested genes with unique Entrez mapping, intersect KEGG','minGSSize':10,'maxGSSize':500,'pvalueCutoff':1,'qvalueCutoff':1,'pAdjustMethod':'BH','report_threshold':0.05,'use_internal_data':False,'seed':20261021,'CPU':1,'inner_threads':1,'memory_limit_GiB':4,'parallel_reason':'Two small ORAs share cached resource; serial is faster than worker setup and avoids extra I/O','expression_read':False,'DE_rerun':False,'GO_rerun':False,'download_budget':'90 seconds each attempt; wait 60 seconds; one retry then stop automatic acquisition; Edge fallback explicitly permitted'})
 print('SETUP_PASS',len(set(paths)),flush=True)
def download():
 assert not (RUN/'DOWNLOAD_STOP.json').exists(),'Automatic budget exhausted; use authorized browser route only'
 urls=[('pathway_hsa_links.tsv','https://rest.kegg.jp/link/hsa/pathway'),('pathway_hsa_names.tsv','https://rest.kegg.jp/list/pathway/hsa'),('pathway_release.txt','https://rest.kegg.jp/info/pathway'),('hsa_release.txt','https://rest.kegg.jp/info/hsa')]
 for name,url in urls:
  target=RUN/'resources'/name
  if target.exists():print('REUSE',name,flush=True);continue
  for a in (1,2):
   start=now();startm=time.monotonic();rec={'url':url,'attempt':a,'start':start,'timeout_seconds':90}
   try:
    req=urllib.request.Request(url,headers={'User-Agent':'Academic-KEGG-resource-recovery/1.0'})
    with urllib.request.urlopen(req,timeout=90) as response:
     data=response.read();rec.update(status=response.status,final_url=response.url,content_type=response.headers.get('Content-Type'),bytes=len(data))
    assert data and b'<html' not in data[:1000].lower(),'Empty/HTML response'
    (RUN/'resources'/f'{name}.attempt{a}.raw').write_bytes(data)
    txt=data.decode('utf-8');assert '\t' in txt if name.endswith('.tsv') else 'Release' in txt,'Unexpected resource format'
    target.write_bytes(data);rec.update(success=True,sha256=sha(target))
   except Exception as e:
    rec.update(success=False,error_type=type(e).__name__,error=str(e))
   rec.update(end=now(),elapsed_seconds=time.monotonic()-startm);writej(RUN/'resources'/f'{name}.attempt{a}.json',rec)
   print(json.dumps(rec),flush=True)
   if rec['success']:break
   if a==2 or rec.get('status') in [401,403] or rec.get('error_type')=='HTTPError':
    writej(RUN/'DOWNLOAD_STOP.json',rec);raise RuntimeError('Automatic download stopped; retain evidence, Edge allowed')
   print('WAIT_60_SECONDS_BEFORE_ONLY_RETRY',flush=True);time.sleep(60)
  time.sleep(0.5)
 writej(RUN/'resources/resource_manifest.json',[{'name':n,'url':u,'bytes':(RUN/'resources'/n).stat().st_size,'sha256':sha(RUN/'resources'/n),'acquired_date_utc':now()} for n,u in urls])
def repair_info_format():
 # HTTP 200 valid date metadata is preserved: repair parser, not network retry.
 stop=json.loads((RUN/'DOWNLOAD_STOP.json').read_text())
 assert stop['status']==200 and stop['error']=='Unexpected resource format'
 name='pathway_release.txt';raw=RUN/'resources'/f'{name}.attempt1.raw'
 txt=raw.read_text(encoding='utf-8');assert txt.startswith('pathway\t') and 'Last update ' in txt
 (RUN/'resources'/name).write_bytes(raw.read_bytes())
 writej(RUN/'info_format_repair.json',{'time':now(),'cause':'Official info endpoint supplies Last update rather than Release; original HTTP 200 bytes are valid','original_stop_retained':True,'data_change':False,'new_request_for_failed_resource':False,'sha256':sha(raw)})
 # hsa metadata is optional provenance, not required for human pathway mapping.
 urls=[('pathway_hsa_links.tsv','https://rest.kegg.jp/link/hsa/pathway'),('pathway_hsa_names.tsv','https://rest.kegg.jp/list/pathway/hsa'),('pathway_release.txt','https://rest.kegg.jp/info/pathway')]
 writej(RUN/'resources/resource_manifest.json',[{'name':n,'url':u,'bytes':(RUN/'resources'/n).stat().st_size,'sha256':sha(RUN/'resources'/n),'acquired_date_utc':now()} for n,u in urls])
 print('FORMAT_REPAIR_PASS_NO_NEW_DOWNLOAD',flush=True)
def remote(label,payload,timeout=90):
 data=transport.request(label,payload,timeout);(RUN/(label+'_receipt.json')).write_bytes(data);print(data.decode(errors='replace'),flush=True);return data
def probe():
 rcode=""".libPaths(c('PARENT/task_library','/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE222318_AZ_AT3_CD8_IDENTITY_STATE_TCR_02_v1/private_R_library',.libPaths()))
suppressPackageStartupMessages({library(clusterProfiler);library(data.table);library(jsonlite);library(digest)})
cat('R_VERSION',as.character(getRversion()),'\\n')
for(p in c('clusterProfiler','DOSE','qvalue','data.table','jsonlite','digest'))cat(p,as.character(packageVersion(p)),find.package(p),'\\n')
for(n in c('download_KEGG','download.KEGG.Path','prepare_KEGG','append_kegg_category','get_KEGG_Env')){cat('\\nFUNCTION',n,'\\n');print(get(n,asNamespace('clusterProfiler')))}
cat('\\nDOSE_INTERNAL\\n');print(get('enricher_internal',asNamespace('DOSE')))
""".replace('PARENT',PARENT)
 payload='REMOTE='+repr(REMOTE)+'\nPARENT='+repr(PARENT)+'\nRCODE='+repr(rcode)+'\n'+r'''
import socket,subprocess,json,os
from pathlib import Path
assert socket.gethostname()=='staru06-server'
p=Path(PARENT);r=Path(REMOTE)
assert json.loads((p/'exit.json').read_text())['exit_code']==0
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
active=[s for s in ps.splitlines() if 'LUO_TARGET_FUNCTION' in s and ('Rscript' in s or '/bin/exec/R' in s or 'supervisor.py' in s)]
assert not active,active
assert not r.exists(),'Recovery already exists remotely; inspect receipts'
r.mkdir(parents=True)
(r/'environment_probe.R').write_text(RCODE)
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
x=subprocess.run(['/usr/local/bin/Rscript',str(r/'environment_probe.R')],capture_output=True,text=True,env=env,timeout=60)
(r/'environment_probe_stdout.log').write_text(x.stdout);(r/'environment_probe_stderr.log').write_text(x.stderr)
print(json.dumps({'host':socket.gethostname(),'active_related':active,'loadavg':os.getloadavg(),'exit_code':x.returncode,'stdout':x.stdout,'stderr':x.stderr}))
'''
 remote('environment_probe01',payload,90)
def stage_preflight():
 assert json.loads((RUN/'environment_probe01_receipt.json').read_text())['exit_code']==0
 files={p.relative_to(RUN).as_posix():base64.b64encode(p.read_bytes()).decode() for p in (RUN/'resources').iterdir() if p.is_file() and (p.name in ['pathway_hsa_links.tsv','pathway_hsa_names.tsv','pathway_release.txt','resource_manifest.json'])}
 files['run_KEGG_only.R']=base64.b64encode((ROOT/'scripts/atlas/HUMAN_CD8_LUO_KEGG_only.R').read_bytes()).decode()
 expected=[{'path':PARENT+'/'+n,'sha256':sha(OLD/n)} for n in ['DE_10_vs_rest.csv','main_ID_mapping.csv','main_DE_ID_selection.csv','run.R','preflight.json','numeric_complete.json']]
 files['input_expected.json']=base64.b64encode(json.dumps(expected).encode()).decode()
 payload='REMOTE='+repr(REMOTE)+'\nFILES='+repr(files)+'\n'+r'''
import json,base64,subprocess,os,resource
from pathlib import Path
r=Path(REMOTE)
assert (r/'environment_probe_stdout.log').exists()
for name,b64 in FILES.items():
 p=r/name;p.parent.mkdir(exist_ok=True,parents=True);assert not p.exists(),name;p.write_bytes(base64.b64decode(b64))
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
x=subprocess.run(['/usr/local/bin/Rscript',str(r/'run_KEGG_only.R'),'preflight',str(r)],capture_output=True,text=True,env=env,timeout=60)
(r/'preflight_stdout.log').write_text(x.stdout);(r/'preflight_stderr.log').write_text(x.stderr)
(r/'preflight_exit.json').write_text(json.dumps({'exit_code':x.returncode}))
print(json.dumps({'exit_code':x.returncode,'stdout':x.stdout,'stderr':x.stderr,'preflight':json.loads((r/'preflight.json').read_text()) if (r/'preflight.json').exists() else None}))
'''
 remote('preflight01',payload,100)
def compute():
 pf=json.loads((RUN/'preflight02_receipt.json').read_text());assert pf['exit_code']==0 and pf['preflight']['status']=='PASS'
 codehash=sha(ROOT/'scripts/atlas/HUMAN_CD8_LUO_KEGG_only.R')
 payload='REMOTE='+repr(REMOTE)+'\nEXPECTED_CODE='+repr(codehash)+'\n'+r'''
import json,subprocess,os,resource,hashlib,datetime
from pathlib import Path
r=Path(REMOTE)
assert json.loads((r/'preflight02_exit.json').read_text())['exit_code']==0
assert hashlib.sha256((r/'run_KEGG_only.R').read_bytes()).hexdigest()==EXPECTED_CODE
assert not (r/'science_started.json').exists() and not (r/'compute_launch.json').exists()
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
(r/'compute_launch.json').write_text(json.dumps({'started':datetime.datetime.now(datetime.timezone.utc).isoformat(),'code_sha256':EXPECTED_CODE,'CPU':1,'memory_GiB':4}))
with (r/'compute_stdout.log').open('x') as out,(r/'compute_stderr.log').open('x') as err:
 p=subprocess.Popen(['/usr/local/bin/Rscript',str(r/'run_KEGG_only.R'),'compute',str(r)],stdout=out,stderr=err,env=env)
 (r/'compute_pid.json').write_text(json.dumps({'pid':p.pid}));rc=p.wait(timeout=60)
(r/'compute_exit.json').write_text(json.dumps({'exit_code':rc}))
print(json.dumps({'exit_code':rc,'stdout':(r/'compute_stdout.log').read_text(),'stderr':(r/'compute_stderr.log').read_text(),'complete':json.loads((r/'numeric_complete.json').read_text()) if (r/'numeric_complete.json').exists() else None}))
'''
 remote('compute01',payload,90)
def collect():
 payload='REMOTE='+repr(REMOTE)+'\n'+r'''
import json,base64,hashlib,subprocess,os
from pathlib import Path
r=Path(REMOTE)
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
active=[x for x in ps.splitlines() if str(r) in x and ('Rscript' in x or '/bin/exec/R' in x)]
assert not active,'Original process still active; do not duplicate'
assert json.loads((r/'numeric_complete.json').read_text())['status']=='KEGG_NUMERIC_COMPLETE'
assert (r/'input_integrity_post.csv').exists()
recovered={'status':'NUMERIC_CHAIN_COMPLETE_RECEIPT_RECOVERED','original_wrapper_exit':1,'model_exit_code':None,'reason':'Original supervisor wait(60) exited; original R continued and emitted terminal numeric receipt; no restart','active_related':active}
assert not (r/'completion_recovery.json').exists();(r/'completion_recovery.json').write_text(json.dumps(recovered))
files=[p for p in r.iterdir() if p.is_file() and chr(92) not in p.name]
out=[{'name':p.name,'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'content':base64.b64encode(p.read_bytes()).decode()} for p in files]
print(json.dumps({'files':out,'active_related':active,'recovery':recovered}))
'''
 data=json.loads(transport.request('collect01',payload,90));dest=RUN/'remote';dest.mkdir(exist_ok=True)
 for f in data['files']:
  assert Path(f['name']).name==f['name'];bb=base64.b64decode(f.pop('content'));assert len(bb)==f['bytes'] and hashlib.sha256(bb).hexdigest()==f['sha256']
  p=dest/f['name'];assert not p.exists();p.write_bytes(bb)
 writej(RUN/'collect01_receipt.json',data);print(json.dumps({'files':len(data['files']),'hash_match':True,'active_related':data['active_related']}))
def repair_path_preflight():
 payload='REMOTE='+repr(REMOTE)+'\n'+r'''
import json,subprocess,os,resource,hashlib
from pathlib import Path
r=Path(REMOTE);assert not (r/'preflight.json').exists() and not (r/'science_started.json').exists()
(r/'resources').mkdir(exist_ok=True)
names=['pathway_hsa_links.tsv','pathway_hsa_names.tsv','pathway_release.txt','resource_manifest.json']
for n in names:
 source=r/('resources'+chr(92)+n);dest=r/'resources'/n
 assert source.exists() and not dest.exists();dest.write_bytes(source.read_bytes())
for rec in json.loads((r/'resources/resource_manifest.json').read_text()):
 p=r/'resources'/rec['name'];assert p.stat().st_size==rec['bytes'] and hashlib.sha256(p.read_bytes()).hexdigest()==rec['sha256']
(r/'path_adapter_repair.json').write_text(json.dumps({'cause':'Windows path separator sent literally to Linux','repair':'copy verified resource bytes to POSIX resource paths; preserve original names and failed preflight logs','scientific_change':False}))
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
resource.setrlimit(resource.RLIMIT_AS,(4*1024**3,4*1024**3))
x=subprocess.run(['/usr/local/bin/Rscript',str(r/'run_KEGG_only.R'),'preflight',str(r)],capture_output=True,text=True,env=env,timeout=60)
(r/'preflight02_stdout.log').write_text(x.stdout);(r/'preflight02_stderr.log').write_text(x.stderr)
(r/'preflight02_exit.json').write_text(json.dumps({'exit_code':x.returncode}))
print(json.dumps({'exit_code':x.returncode,'stdout':x.stdout,'stderr':x.stderr,'preflight':json.loads((r/'preflight.json').read_text()) if (r/'preflight.json').exists() else None}))
'''
 remote('preflight02',payload,90)
def status():
 payload='REMOTE='+repr(REMOTE)+'\n'+r'''
import json,subprocess,os
from pathlib import Path
r=Path(REMOTE)
ps=subprocess.check_output(['ps','-u',str(os.getuid()),'-o','pid=,lstart=,args='],text=True)
print(json.dumps({'files':[(p.name,p.stat().st_size) for p in r.iterdir() if p.is_file()], 'receipts':{n:(r/n).read_text() for n in ['compute_pid.json','compute_stdout.log','compute_stderr.log','numeric_complete.json','actual_KEGG_method_source.txt'] if (r/n).exists()},'active_related':[s for s in ps.splitlines() if str(r) in s and ('Rscript' in s or '/bin/exec/R' in s)]}))
'''
 remote('status01',payload,90)
if __name__=='__main__':
 {'setup':setup,'download':download,'probe':probe,'repair_info':repair_info_format,'stage':stage_preflight,'repair_paths':repair_path_preflight,'compute':compute,'collect':collect,'status':status}[sys.argv[1]]()
