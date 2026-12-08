"""Bounded transport for the authorized HLA-DRB1 comparison."""
import sys,json,hashlib,base64,shutil,subprocess,tarfile
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as tr
import gse309462_qc_entry_control01 as binary
TASK='HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01'
RUN=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_v1/run01'
DESIGN=ROOT/'results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_design_v1'
PARENT=ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_HLADRB1_SYMPTOM_STATE_GAP_01_v1/run01'
RP='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
ENV='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python'
tr.RUN=RUN;tr.REMOTE=REMOTE;binary.RUN=RUN;binary.REMOTE=REMOTE
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,v):
 with Path(p).open('x',encoding='utf-8') as f:json.dump(v,f,ensure_ascii=False,indent=2)
def init():
 import csv,ast
 assert not RUN.exists(),'Existing run: inspect instead of duplicate'
 freeze=load(DESIGN/'freeze_record.json');items=freeze['inputs']+[freeze['taskbook'],freeze['eligibility']]
 for r in items:assert sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes'],r['path']
 archives=load(PARENT/'input_pre.json')['archives']
 for r in archives:assert sha(ROOT/r['source_path'])==r['sha256']
 RUN.mkdir(parents=True)
 for name in ('PROJECT_CURRENT.md','STATUS.md','AGENTS.md'):shutil.copy2(ROOT/name,RUN/(name+'.before'))
 shutil.copy2(ROOT/freeze['taskbook']['path'],RUN/'taskbook_snapshot.md')
 science=ROOT/'scripts/governance/gse309462_hladr_gap01.py';ast.parse(science.read_text())
 with (DESIGN/'frozen_patient_eligibility.csv').open(encoding='utf-8-sig',newline='') as f:elig=list(csv.DictReader(f))
 specs=[];protected=[]
 for e in elig:
  ar=next(r for r in archives if r['sample']==e['sample']);arpath=RP+'/input/sources/'+Path(ar['source_path']).name
  specs.append(dict(sample=e['sample'],GSM=e['GSM'],group=e['author_clinical_group'],n_memory=int(e['n_memory']),n_cytotoxic=int(e['n_cytotoxic']),include_ge5=e['primary_ge5']=='True',include_ge3=e['sensitivity_ge3']=='True',archive=arpath,archive_sha256=ar['sha256']))
  protected.append(dict(path=arpath,sha256=ar['sha256'],bytes=ar['bytes']))
  for name in ('cell_entry_evidence.csv','complete.json'):
   p=PARENT/'remote_final/outputs'/e['sample']/name;protected.append(dict(path=RP+'/outputs/'+e['sample']+'/'+name,sha256=sha(p),bytes=p.stat().st_size))
 cfg=dict(task=TASK,parent=RP,eligibility=specs,protected_remote=protected,script_sha256=sha(science),taskbook_sha256=freeze['taskbook']['sha256'])
 save(RUN/'config.json',cfg);save(RUN/'input_pre_local.json',dict(files=items,archives=archives))
 save(RUN/'authorization.json',dict(time=tr.now(),user='执行冻结任务书；>=5主分析、>=3敏感性；保留Sample4及深度检查；不改名单不扩展；完成停止验收',local_free_memory_GiB=2.0,server=True,workers=2,internal_threads=1,memory_budget_GiB=8))
 save(RUN/'prelaunch_code_review.json',dict(time=tr.now(),syntax='PASS',reviewed=['studentized absolute permutation','patient equal weighting','constant variance NA','maximum-cardinality min-cost quality matching','quality freeze before target read','state/key reuse','Sample10 not extracted'],initial_local_scipy_missing=True,initial_discovery_rg_glob_error='Windows wildcard corrected; no science executed',dependency_resolution='Reuse existing server private environment; no shared upgrades',scientific_rules_changed=False))
 tr.log('AUTHORIZED_M0',script_sha256=cfg['script_sha256'],local_scientific_started=False)
def preflight():
 script=ROOT/'scripts/governance/gse309462_hladr_gap01.py';cfg=load(RUN/'config.json')
 payload='root='+repr(REMOTE)+'\nenvpath='+repr(ENV)+'\ncfg='+repr(cfg)+'\nsource='+repr(base64.b64encode(script.read_bytes()).decode())+'\n'+r'''
import os,json,base64,hashlib,subprocess,shutil
from pathlib import Path
r=Path(root);assert not r.exists(),'Remote run exists: inspect, do not duplicate'
mem={line.split(':')[0]:int(line.split()[1]) for line in Path('/proc/meminfo').read_text().splitlines() if line.startswith(('MemAvailable:','MemTotal:'))}
assert mem['MemAvailable']>10*1024*1024,'Insufficient memory'
r.mkdir(parents=True);s=r/'gse309462_hladr_gap01.py';s.write_bytes(base64.b64decode(source));assert hashlib.sha256(s.read_bytes()).hexdigest()==cfg['script_sha256']
(r/'config.json').write_text(json.dumps(cfg,indent=2))
(r/'resource_probe.json').write_text(json.dumps(dict(host=os.uname().nodename,cpus=os.cpu_count(),load=os.getloadavg(),memory_KiB=mem,disk_free=shutil.disk_usage(r).free)))
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
p=subprocess.run([envpath,str(s),'preflight',str(r)],capture_output=True,text=True,timeout=40,env=e)
(r/'preflight.stdout').write_text(p.stdout);(r/'preflight.stderr').write_text(p.stderr)
print(json.dumps(dict(exit=p.returncode,stdout=p.stdout,stderr=p.stderr,receipt=json.loads((r/'environment_preflight.json').read_text()) if (r/'environment_preflight.json').exists() else None,resources=json.loads((r/'resource_probe.json').read_text()))))
'''
 res=json.loads(tr.request('ssh01_environment_synthetic',payload));save(RUN/'preflight_result.json',res);print(json.dumps(res,indent=2));assert res['exit']==0
def launch():
 assert load(RUN/'preflight_result.json')['exit']==0
 payload='root='+repr(REMOTE)+'\nenvpath='+repr(ENV)+'\n'+r'''
import os,json,subprocess
from pathlib import Path
r=Path(root);assert json.loads((r/'environment_preflight.json').read_text())['status']=='PASS';assert not (r/'science_pid.json').exists() and not (r/'science.lock').exists()
cmd=[envpath,str(r/'gse309462_hladr_gap01.py'),'run',str(r)]
wrapper='import subprocess,json,time,os,signal\nfrom pathlib import Path\nr=Path('+repr(str(r))+')\nwith (r/"science.stdout").open("xb") as o,(r/"science.stderr").open("xb") as e:\n p=subprocess.Popen('+repr(cmd)+',stdout=o,stderr=e,start_new_session=True)\n (r/"science_pid.json").write_text(json.dumps(dict(pid=p.pid,start=time.time(),cmd='+repr(cmd)+')))\n peak=0\n while p.poll() is None:\n  rows=subprocess.check_output(["ps","-u",str(os.getuid()),"-o","pid=,ppid=,rss="],text=True)\n  procs=[list(map(int,line.split())) for line in rows.splitlines() if len(line.split())==3]\n  ids={p.pid}\n  for _ in range(5): ids.update(pid for pid,ppid,rss in procs if ppid in ids)\n  rss=sum(rss for pid,ppid,rss in procs if pid in ids);peak=max(peak,rss)\n  if rss>8*1024*1024:\n   (r/"resource_stop.json").write_text(json.dumps(dict(RSS_KiB=rss,budget_GiB=8)))\n   os.killpg(p.pid,signal.SIGTERM);break\n  time.sleep(3)\n rc=p.wait()\n(r/"science_exit.json").write_text(json.dumps(dict(exit=rc,time=time.time(),peak_family_RSS_KiB=peak)))\n'
(r/'supervisor.py').write_text(wrapper)
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
with (r/'supervisor.stdout').open('xb') as o,(r/'supervisor.stderr').open('xb') as er:p=subprocess.Popen(['python3',str(r/'supervisor.py')],stdout=o,stderr=er,env=e,start_new_session=True)
print(json.dumps(dict(supervisor_pid=p.pid,cmd=cmd)))
'''
 res=json.loads(tr.request('ssh02_launch',payload));save(RUN/'launch_receipt.json',res);print(res)
def status(label):
 payload='root='+repr(REMOTE)+'\n'+r'''
import json
from pathlib import Path
r=Path(root);out={}
for n in ['science_pid.json','science_exit.json','depth_freeze.json','numeric_summary.json']:
 if (r/n).exists():out[n]=json.loads((r/n).read_text())
if 'science_pid.json' in out:
 p=Path('/proc')/str(out['science_pid.json']['pid'])/'cmdline';out['task_process_active']=p.exists() and str(r).encode() in p.read_bytes()
for n in ['execution.jsonl','science.stderr','supervisor.stderr']:
 if (r/n).exists():out[n]=(r/n).read_text()[-10000:]
print(json.dumps(out))
'''
 res=json.loads(tr.request(label,payload));save(RUN/(label+'.json'),res);print(json.dumps(res,indent=2))
def collect():
 payload='root='+repr(REMOTE)+'\n'+r'''
import json,hashlib,tarfile,shutil
from pathlib import Path
r=Path(root);assert json.loads((r/'science_exit.json').read_text())['exit']==0;assert (r/'input_post.json').exists()
pid=json.loads((r/'science_pid.json').read_text())['pid'];p=Path('/proc')/str(pid)/'cmdline';assert not p.exists() or str(r).encode() not in p.read_bytes()
shutil.copyfile(r/'execution.jsonl',r/'execution.jsonl.sealed')
files=[p for p in r.rglob('*') if p.is_file() and p.name not in ('delivery.tar','output_manifest.json')];records=[]
for p in files:
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 records.append(dict(path=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=h))
m=r/'output_manifest.json';m.write_text(json.dumps(dict(files=records),indent=2));files.append(m)
with tarfile.open(r/'delivery.tar','w') as t:
 for p in files:t.add(p,arcname=str(p.relative_to(r)),recursive=False)
p=r/'delivery.tar'
with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
print(json.dumps(dict(path=str(p),bytes=p.stat().st_size,sha256=h,n_files=len(records))))
'''
 receipt=json.loads(tr.request('ssh_delivery_prepare',payload));save(RUN/'delivery_archive_receipt.json',receipt)
 code='import sys,shutil\nfrom pathlib import Path\np=Path('+repr(receipt['path'])+')\nwith p.open("rb") as f:shutil.copyfileobj(f,sys.stdout.buffer,1024*1024)\n'
 p=binary.binary_request('ssh_delivery_fetch',code);assert sha(p)==receipt['sha256'] and p.stat().st_size==receipt['bytes']
 dest=RUN/'remote_final';dest.mkdir(exist_ok=False)
 with tarfile.open(p) as t:
  for m in t.getmembers():
   assert m.isfile();out=(dest/m.name).resolve();assert out.is_relative_to(dest.resolve());out.parent.mkdir(parents=True,exist_ok=True)
   with t.extractfile(m) as inp,out.open('xb') as f:shutil.copyfileobj(inp,f)
 man=load(dest/'output_manifest.json')
 for r in man['files']:assert sha(dest/r['path'])==r['sha256'] and (dest/r['path']).stat().st_size==r['bytes']
 pre=load(RUN/'input_pre_local.json')
 for r in pre['files']:assert sha(ROOT/r['path'])==r['sha256']
 for r in pre['archives']:assert sha(ROOT/r['source_path'])==r['sha256']
 save(RUN/'delivery_verification.json',dict(time=tr.now(),status='PASS',files=len(man['files']),local_remote_bytes_hash_equal=True,local_frozen_inputs_unchanged=len(pre['files']),local_archives_unchanged=len(pre['archives'])))
 print('COLLECT PASS',len(man['files']))
if __name__=='__main__':
 if sys.argv[1]=='status':status(sys.argv[2])
 else:{'init':init,'preflight':preflight,'launch':launch,'collect':collect}[sys.argv[1]]()
