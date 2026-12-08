"""Task-scoped control; authorized QC only, frozen scientific design unchanged."""
import sys,json,hashlib,shutil,base64,subprocess,os,tarfile,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as transport
RUN=ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01'
ENV='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/private_env/bin/python'
transport.RUN=RUN;transport.REMOTE=REMOTE
def save(p,x):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def init():
 assert not RUN.exists(),'Existing run: inspect, do not duplicate'
 freeze=json.loads((ROOT/'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_design_v1/freeze_record.json').read_text())
 rows=freeze['protected_inputs']+[freeze['taskbook']]
 for r in rows:assert sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes'],r['path']
 for r in freeze['canonical_source_archives']:assert sha(ROOT/r['source_path'])==r['sha256'] and (ROOT/r['source_path']).stat().st_size==r['bytes'],r['sample']
 RUN.mkdir(parents=True)
 save(RUN/'input_pre.json',dict(artifacts=rows,archives=freeze['canonical_source_archives'],live_hash_verified=True))
 for name in ('PROJECT_CURRENT.md','STATUS.md','AGENTS.md'):shutil.copy2(ROOT/name,RUN/(name+'.before'))
 shutil.copy2(ROOT/freeze['taskbook']['path'],RUN/'taskbook_snapshot.md')
 save(RUN/'authorization.json',dict(time=transport.now(),user='按冻结任务书执行GSE309462独立QC和CD8入口；启动前检查代码环境；保留预检；不看HLA差异、不做症状统计、不筛Tpex；完成后停止验收。',scientific_parameters_unchanged=True,local_available_GiB=14.46,server_required_by_design=True))
 transport.log('AUTHORIZED_M0',scientific_started=False,protected_files=len(rows),archives=12)
def probe():
 code='import importlib.metadata as im,json,inspect,scrublet; print(json.dumps(dict(versions={p:im.version(p) for p in ["scrublet","numpy","scipy","scikit-learn","scikit-image","pandas","numba","umap-learn"]},constructor=str(inspect.signature(scrublet.Scrublet)),pipeline=str(inspect.signature(scrublet.Scrublet.scrub_doublets)))))'
 payload='env='+repr(ENV)+'\nremote='+repr(REMOTE)+'\ncode='+repr(code)+'\n'+r'''
import os,json,subprocess,shutil
from pathlib import Path
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
p=subprocess.run([env,'-c',code],capture_output=True,text=True,env=e,timeout=40)
print(json.dumps(dict(host=os.uname().nodename,cpus=os.cpu_count(),load=os.getloadavg(),memory=Path('/proc/meminfo').read_text(),disk=shutil.disk_usage('/home/data/t130627/coronary_Tcell')._asdict(),existing_task=Path(remote).exists(),env_exit=p.returncode,env_stdout=p.stdout,env_stderr=p.stderr)))
'''
 r=json.loads(transport.request('ssh01_resource_environment_probe',payload));save(RUN/'remote_resource_environment_probe.json',r);print(json.dumps(r,indent=2))
def preflight():
 script=ROOT/'scripts/governance/gse309462_qc_entry01.py';old=ROOT/'scripts/governance/gse309462_panel_coverage01.py'
 cfg=dict(root=REMOTE,env=ENV,script=base64.b64encode(script.read_bytes()).decode(),script_hash=sha(script),old=base64.b64encode(old.read_bytes()).decode(),old_hash=sha(old))
 payload='cfg='+repr(cfg)+'\n'+r'''
import os,json,base64,hashlib,subprocess,zipfile
from pathlib import Path
r=Path(cfg['root']);r.mkdir(parents=True,exist_ok=False);(r/'input').mkdir()
for name,data,h in [('gse309462_qc_entry01.py',cfg['script'],cfg['script_hash']),('input/frozen_panel_rules.py',cfg['old'],cfg['old_hash'])]:
 b=base64.b64decode(data);assert hashlib.sha256(b).hexdigest()==h;(r/name).write_bytes(b)
wheel=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_INPUT_CD8_FEASIBILITY_01_v1/run01/input/scrublet-0.2.3-py3-none-any.whl')
assert hashlib.sha256(wheel.read_bytes()).hexdigest()=='92b8a0206fc710b397c8dd535ac75d26242dea0976d8aa632e3765438b60478a'
with zipfile.ZipFile(wheel) as z:
 expected={n:hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.startswith('scrublet/') and n.endswith('.py')}
code='import scrublet,hashlib,json;from pathlib import Path;p=Path(scrublet.__file__).parent;print(json.dumps({"scrublet/"+x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in p.glob("*.py")}))'
p=subprocess.run([cfg['env'],'-c',code],capture_output=True,text=True,timeout=25);assert p.returncode==0,p.stderr
actual=json.loads(p.stdout);assert all(actual[k]==v for k,v in expected.items()),'Installed Scrublet source differs from official wheel'
(r/'official_source_integrity.json').write_text(json.dumps(dict(wheel=str(wheel),wheel_sha256=hashlib.sha256(wheel.read_bytes()).hexdigest(),installed_source=actual,all_match=True)))
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
cmd=[cfg['env'],str(r/'gse309462_qc_entry01.py'),'preflight',str(r)]
wrapper='import subprocess,json,time\nfrom pathlib import Path\nr=Path('+repr(str(r))+')\nwith (r/"preflight.stdout").open("xb") as o,(r/"preflight.stderr").open("xb") as e:\n p=subprocess.Popen('+repr(cmd)+',stdout=o,stderr=e)\n (r/"preflight_pid.json").write_text(json.dumps(dict(pid=p.pid,start=time.time(),cmd='+repr(cmd)+')))\n rc=p.wait()\n(r/"preflight_exit.json").write_text(json.dumps(dict(exit=rc,time=time.time())))\n'
(r/'preflight_supervisor.py').write_text(wrapper)
with (r/'preflight_supervisor.stdout').open('xb') as o,(r/'preflight_supervisor.stderr').open('xb') as err:
 p=subprocess.Popen(['python3',str(r/'preflight_supervisor.py')],stdout=o,stderr=err,env=e,start_new_session=True)
print(json.dumps(dict(supervisor_pid=p.pid,root=str(r),script_sha256=cfg['script_hash'],source_integrity=True)))
'''
 r=json.loads(transport.request('ssh02_stage_synthetic_preflight',payload));save(RUN/'preflight_launch.json',r);print(r)
def status(label):
 payload='root='+repr(REMOTE)+'\n'+r'''
import json,os
from pathlib import Path
r=Path(root);out={}
for name in ('preflight_exit.json','environment_preflight.json','official_source_integrity.json','science_pid.json','science_exit.json','numeric_complete.json'):
 p=r/name
 if p.exists():out[name]=json.loads(p.read_text())
for name in ('preflight.stdout','preflight.stderr','science.stdout','science.stderr','execution.jsonl'):
 p=r/name
 if p.exists():out[name]=p.read_text(errors='replace')[-6000:]
out['sample_receipts']=[json.loads(p.read_text()) for p in (r/'outputs').glob('Sample*/complete.json')]
out['sample_errors']=[dict(path=str(p),error=json.loads(p.read_text())) for p in (r/'outputs').glob('Sample*/error.json')]
print(json.dumps(out))
'''
 r=json.loads(transport.request(label,payload));save(RUN/(label+'.json'),r)
 for name in ('environment_preflight.json','official_source_integrity.json','numeric_complete.json'):
  if name in r and not (RUN/name).exists():save(RUN/name,r[name])
 brief={k:v for k,v in r.items() if k not in ('environment_preflight.json','numeric_complete.json','sample_receipts')}
 brief['completed_samples']=[(x['sample'],x['coverage'][0]['n']) for x in r['sample_receipts']]
 print(json.dumps(brief,indent=2))
def binary_request(label,code,source=None):
 assert not (RUN/'CONNECTION_STOP.json').exists()
 d=RUN/label;d.mkdir(exist_ok=False)
 encoded=base64.b64encode(code.encode()).decode();cmd=transport.SSH[:-1]+['python3 -c '+repr('import base64;exec(base64.b64decode("'+encoded+'"))')]
 for attempt in (1,2):
  start=transport.now();transport.log('BINARY_TRANSPORT_START',label=label,attempt=attempt,source_bytes=source.stat().st_size if source else None,argv=cmd[:-1]+['python3 -c <task payload; hash recorded>'],payload_sha256=hashlib.sha256(code.encode()).hexdigest())
  timeout=False
  with (source.open('rb') if source else open(os.devnull,'rb')) as inp,(d/f'attempt{attempt}.stdout').open('xb') as out,(d/f'attempt{attempt}.stderr').open('xb') as err:
   p=subprocess.Popen(cmd,stdin=inp,stdout=out,stderr=err)
   try:rc=p.wait(timeout=1800)
   except subprocess.TimeoutExpired:timeout=True;p.kill();p.wait();rc=None
  stderr=(d/f'attempt{attempt}.stderr').read_text(errors='replace');stage='REMOTE_EXEC' if 'Sending command:' in stderr else 'AUTHENTICATED' if 'Authenticated to ' in stderr else 'TCP' if 'Connection established' in stderr else 'UNKNOWN'
  receipt=dict(start=start,end=transport.now(),exit=rc,timeout=timeout,protocol_stage=stage,payload_sha256=hashlib.sha256(code.encode()).hexdigest(),label=label,attempt=attempt)
  save(d/f'attempt{attempt}.json',receipt);transport.log('BINARY_TRANSPORT_END',**receipt)
  if rc==0:return d/f'attempt{attempt}.stdout'
  if rc not in (None,255):raise RuntimeError('Remote payload error; inspect without transport retry')
  hard=any(s in stderr for s in ('Permission denied','Host key verification failed','REMOTE HOST IDENTIFICATION HAS CHANGED'))
  temporary=any(s in stderr.lower() for s in ('connection closed','connection reset','connection timed out','maxstartups'))
  if hard or timeout or not temporary or attempt==2:
   save(RUN/'CONNECTION_STOP.json',receipt);raise RuntimeError('Transport stopped; inspect saved evidence')
  transport.log('RETRY_WAIT',seconds=60);time.sleep(60)
def stage():
 assert load_local('environment_preflight.json')['status']=='PASS'
 p=RUN/'staging_input.tar';assert not p.exists(),'Staging tar already exists; inspect receipts'
 before=load_local('input_pre.json');items=[]
 for r in before['archives']:
  source=ROOT/r['source_path'];items.append(dict(path='sources/'+source.name,source=str(source),bytes=source.stat().st_size,sha256=sha(source)))
 for i in range(1,13):
  for name in ('cell_panel_evidence.csv','complete.json','feature_routes.csv'):
   source=ROOT/f'results/HUMAN_GSE309462_MINIMAL_CD8_COVERAGE_01_v1/patients/Sample{i}/{name}'
   items.append(dict(path=f'Sample{i}/{name}',source=str(source),bytes=source.stat().st_size,sha256=sha(source)))
 with tarfile.open(p,'w') as t:
  for item in items:t.add(item['source'],arcname=item['path'],recursive=False)
 save(RUN/'input_transport_manifest.json',dict(files=items,archive_bytes=p.stat().st_size,archive_sha256=sha(p)))
 cfg=dict(root=REMOTE,sha256=sha(p),bytes=p.stat().st_size,files=items)
 code='cfg='+repr(cfg)+'\n'+r'''
import sys,json,hashlib,tarfile,shutil
from pathlib import Path
r=Path(cfg['root']);p=r/'staging_input.tar';partial=r/'staging_input.tar.partial'
if not p.exists():
 if partial.exists():
  target=partial.with_name('staging_input.tar.prior_partial');assert not target.exists();partial.rename(target)
 with partial.open('xb') as out:shutil.copyfileobj(sys.stdin.buffer,out,1024*1024)
 assert partial.stat().st_size==cfg['bytes']
 with partial.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==cfg['sha256']
 partial.rename(p)
else:
 with p.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==cfg['sha256']
expected={x['path']:x for x in cfg['files']};done=[]
with tarfile.open(p) as t:
 assert {m.name for m in t.getmembers()}==set(expected)
 for m in t.getmembers():
  assert m.isfile();target=(r/'input'/m.name).resolve();assert target.is_relative_to((r/'input').resolve())
  target.parent.mkdir(parents=True,exist_ok=True)
  if not target.exists():
   with t.extractfile(m) as src,target.open('xb') as out:shutil.copyfileobj(src,out)
  with target.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
  assert h==expected[m.name]['sha256'] and target.stat().st_size==expected[m.name]['bytes'];done.append(dict(path=m.name,sha256=h,bytes=target.stat().st_size))
receipt=dict(status='STAGING_PASS',archive_sha256=cfg['sha256'],files=done)
(r/'staging_receipt.json').write_text(json.dumps(receipt,indent=2));print(json.dumps(receipt))
'''
 output=binary_request('ssh04_input_staging',code,p);save(RUN/'staging_receipt.json',json.loads(output.read_text()));print('STAGING PASS',len(items))
def load_local(name):return json.loads((RUN/name).read_text(encoding='utf-8-sig'))
def launch():
 assert load_local('staging_receipt.json')['status']=='STAGING_PASS'
 s=ROOT/'scripts/governance/gse309462_qc_entry01.py';old=ROOT/'scripts/governance/gse309462_panel_coverage01.py'
 cfg=dict(root=REMOTE,env=ENV,script_sha256=sha(s),old_rules_sha256=sha(old))
 save(RUN/'execution_freeze.json',cfg)
 code='cfg='+repr(cfg)+'\n'+r'''
import os,json,subprocess,hashlib
from pathlib import Path
r=Path(cfg['root']);assert json.loads((r/'environment_preflight.json').read_text())['status']=='PASS';assert json.loads((r/'staging_receipt.json').read_text())['status']=='STAGING_PASS'
assert not (r/'science_pid.json').exists() and not (r/'science.lock').exists()
assert hashlib.sha256((r/'gse309462_qc_entry01.py').read_bytes()).hexdigest()==cfg['script_sha256']
(r/'execution_freeze.json').write_text(json.dumps(cfg,indent=2))
cmd=[cfg['env'],str(r/'gse309462_qc_entry01.py'),'run',str(r)]
wrapper='import subprocess,json,time,os,signal\nfrom pathlib import Path\nr=Path('+repr(str(r))+')\nwith (r/"science.stdout").open("xb") as o,(r/"science.stderr").open("xb") as e:\n p=subprocess.Popen('+repr(cmd)+',stdout=o,stderr=e,start_new_session=True)\n (r/"science_pid.json").write_text(json.dumps(dict(pid=p.pid,start=time.time(),cmd='+repr(cmd)+')))\n peak=0\n while p.poll() is None:\n  rows=subprocess.check_output(["ps","-u",str(os.getuid()),"-o","pid=,ppid=,rss="],text=True)\n  procs=[list(map(int,line.split())) for line in rows.splitlines() if len(line.split())==3]\n  ids={p.pid}\n  for _ in range(5): ids.update(pid for pid,ppid,rss in procs if ppid in ids)\n  rss=sum(rss for pid,ppid,rss in procs if pid in ids);peak=max(peak,rss)\n  if rss>16*1024*1024:\n   (r/"resource_stop.json").write_text(json.dumps(dict(RSS_KiB=rss,budget_GiB=16,reason="Memory budget exceeded")))\n   os.killpg(p.pid,signal.SIGTERM);break\n  time.sleep(5)\n rc=p.wait()\n(r/"science_exit.json").write_text(json.dumps(dict(exit=rc,time=time.time(),peak_family_RSS_KiB=peak)))\n'
(r/'science_supervisor.py').write_text(wrapper)
e=os.environ.copy();e.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_NUM_THREADS='1')
with (r/'science_supervisor.stdout').open('xb') as o,(r/'science_supervisor.stderr').open('xb') as err:p=subprocess.Popen(['python3',str(r/'science_supervisor.py')],stdout=o,stderr=err,env=e,start_new_session=True)
print(json.dumps(dict(supervisor_pid=p.pid,command=cmd,workers=2,threads_each=1,memory_GiB=16)))
'''
 r=json.loads(transport.request('ssh05_launch_science',code));save(RUN/'science_launch.json',r);print(r)
def collect():
 code='root='+repr(REMOTE)+'\n'+r'''
import json,hashlib,tarfile,shutil
from pathlib import Path
r=Path(root);assert json.loads((r/'science_exit.json').read_text())['exit']==0
assert len(list((r/'outputs').glob('Sample*/complete.json')))==12
pid=json.loads((r/'science_pid.json').read_text())['pid'];proc=Path('/proc')/str(pid)/'cmdline'
assert not proc.exists() or str(r).encode() not in proc.read_bytes(),'Task still running'
checks=[]
for f in json.loads((r/'staging_receipt.json').read_text())['files']:
 p=r/'input'/f['path']
 with p.open('rb') as h:d=hashlib.file_digest(h,'sha256').hexdigest()
 assert d==f['sha256'] and p.stat().st_size==f['bytes'];checks.append(dict(path=f['path'],sha256=d,unchanged=True))
freeze=json.loads((r/'execution_freeze.json').read_text())
for p,key in [(r/'gse309462_qc_entry01.py','script_sha256'),(r/'input/frozen_panel_rules.py','old_rules_sha256')]:assert hashlib.sha256(p.read_bytes()).hexdigest()==freeze[key]
(r/'input_post.json').write_text(json.dumps(dict(files=checks,script_unchanged=True,old_rules_unchanged=True,process_ended=True),indent=2))
shutil.copy2(r/'execution.jsonl',r/'execution.jsonl.sealed')
files=list((r/'outputs').rglob('*'))+[p for p in r.iterdir() if p.is_file() and p.suffix in ('.json','.jsonl','.py','.stdout','.stderr','.sealed')]
files=[p for p in files if p.is_file() and p.name not in ('remote_output_manifest.json','delivery_archive_receipt.json')]
rows=[]
for p in sorted(files):
 with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
 rows.append(dict(path=str(p.relative_to(r)),bytes=p.stat().st_size,sha256=h))
manifest=r/'remote_output_manifest.json';manifest.write_text(json.dumps(dict(files=rows,self_excluded=True),indent=2))
tarpath=r/'delivery.tar'
with tarfile.open(tarpath,'w') as t:
 for p in files+[manifest]:t.add(p,arcname=str(p.relative_to(r)),recursive=False)
with tarpath.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
print(json.dumps(dict(path=str(tarpath),bytes=tarpath.stat().st_size,sha256=h,n_files=len(rows))))
'''
 receipt=json.loads(transport.request('ssh_delivery_prepare',code));save(RUN/'delivery_archive_receipt.json',receipt)
 code='import sys,shutil\nfrom pathlib import Path\np=Path('+repr(receipt['path'])+')\nwith p.open("rb") as f:shutil.copyfileobj(f,sys.stdout.buffer,1024*1024)\n'
 p=binary_request('ssh_delivery_fetch',code);assert p.stat().st_size==receipt['bytes'] and sha(p)==receipt['sha256']
 dest=RUN/'remote_final';dest.mkdir(exist_ok=False)
 with tarfile.open(p) as t:
  for m in t.getmembers():
   assert m.isfile();target=(dest/m.name).resolve();assert target.is_relative_to(dest.resolve());target.parent.mkdir(parents=True,exist_ok=True)
   with t.extractfile(m) as inp,target.open('xb') as out:shutil.copyfileobj(inp,out)
 manifest=json.loads((dest/'remote_output_manifest.json').read_text());verified=[]
 for r in manifest['files']:
  target=dest/r['path'];assert target.stat().st_size==r['bytes'] and sha(target)==r['sha256'];verified.append(r['path'])
 save(RUN/'delivery_verification.json',dict(status='PASS',file_count=len(verified),remote_local_bytes_and_sha_identical=True,archive_sha256=receipt['sha256']))
 print('COLLECT PASS',len(verified))
if __name__=='__main__':
 sys.stdout.reconfigure(encoding='utf-8')
 if sys.argv[1]=='status':status(sys.argv[2])
 else:{'init':init,'probe':probe,'preflight':preflight,'stage':stage,'launch':launch,'collect':collect}[sys.argv[1]]()
