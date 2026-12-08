"""Task-scoped preparation/transport; never runs old analysis entry points."""
from pathlib import Path
import sys,json,csv,hashlib,shutil,base64,subprocess,time
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1'
OLD=ROOT/'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01'
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_A_VS_B_RNA_01_v1'
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_GSE253903_feasibility_transport as tr
tr.RUN=RUN;tr.REMOTE=REMOTE
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def put(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
def dns_retry(payload):
 d=RUN/'ssh01_environment_probe';first=json.loads((d/'attempt1.json').read_text())
 assert first['exit']==255 and first['stage']=='UNKNOWN'
 assert b'Could not resolve hostname' in (d/'attempt1.stderr').read_bytes()
 assert hashlib.sha256(payload.encode()).hexdigest()==first['payload_sha256']
 assert not (d/'attempt2.json').exists()
 elapsed=(datetime.now(timezone.utc)-datetime.fromisoformat(first['end'])).total_seconds()
 if elapsed<60:time.sleep(60-elapsed)
 begin=tr.now();start=time.monotonic();timeout=False
 try:
  p=subprocess.run(tr.SSH,input=payload.encode(),capture_output=True,timeout=55);out,err,rc=p.stdout,p.stderr,p.returncode
 except subprocess.TimeoutExpired as e:out,err,rc=e.stdout or b'',e.stderr or b'',None;timeout=True
 (d/'attempt2.stdout').write_bytes(out);(d/'attempt2.stderr').write_bytes(err)
 text=err.decode(errors='replace');stage='REMOTE_EXEC' if 'Sending command:' in text else 'AUTHENTICATED' if 'Authenticated to ' in text else 'TCP' if 'Connection established' in text else 'DNS_OR_PRECONNECTION'
 rec=dict(start=begin,end=tr.now(),seconds=time.monotonic()-start,argv=tr.SSH,payload_sha256=first['payload_sha256'],exit=rc,timeout=timeout,stage=stage,reason='Single remaining retry after >=60s for DNS resolution failure; legacy matcher did not classify DNS as transient')
 put(d/'attempt2.json',rec);tr.log('CONNECTION',label='ssh01_environment_probe',attempt=2,**rec)
 if rc!=0:put(RUN/'receipts/connection_final_stop.json',rec);raise RuntimeError('Second connection failed; STOP all connection/transport until user recovery')
 old=RUN/'CONNECTION_STOP.json';archive=RUN/'receipts/initial_dns_matcher_stop_preserved.json'
 assert old.resolve().is_relative_to(ROOT.resolve()) and archive.resolve().is_relative_to(ROOT.resolve()) and not archive.exists()
 old.rename(archive)
 put(RUN/'receipts/dns_retry_recovery.json',rec)
 return out.decode()
def init():
 RUN.mkdir(exist_ok=False)
 for d in ['inputs','code','logs','receipts','tables','figures','reports','administrative_before']:(RUN/d).mkdir()
 for n in ['PROJECT_CURRENT.md','STATUS.md']:
  shutil.copy2(ROOT/n,RUN/'administrative_before'/n)
 files={n:OLD/'inputs'/n for n in ['cells.csv','definition.csv','endpoints.csv','gene_sets41.json','counts_source_receipt.json']}
 files['approved_plan.md']=ROOT/'reports/planning/PUBLICATION_EVIDENCE_REVIEW_20261017_v1/NEXT_STEP_PLAN_REVIEW.md'
 files['planned_patient_counts.csv']=ROOT/'reports/planning/PUBLICATION_EVIDENCE_REVIEW_20261017_v1/NEXT_STEP_PLAN_REVIEW_COUNTS.csv'
 files['original_edgeR.R']=OLD/'code/HUMAN_GSE246315_paired_replication_v1b.R'
 files['original_fgsea.R']=OLD/'code/HUMAN_GSE246315_FROZEN41_run.R'
 files['original_g314596.R']=OLD/'code/g314596_analysis.R'
 files['original_design.json']=OLD/'design_freeze.json'
 files['existing_AB_protein_key_contrasts.csv']=ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/AB_protein_key_contrasts.csv'
 manifest=[]
 for name,p in files.items():
  dest=RUN/('code' if name.endswith('.R') else 'inputs')/name
  shutil.copy2(p,dest);manifest.append(dict(source=str(p),path=str(dest.relative_to(RUN)).replace('\\','/'),sha256=sha(p),bytes=p.stat().st_size))
 put(RUN/'receipts/source_manifest.json',manifest)
 (RUN/'AUTHORIZATION.md').write_text('''# HUMAN-GSE314596-A-VS-B-RNA-01 启动授权
2026-10-17，项目统筹父线程 01a13b36-3754-73b6-b882-20222f22e03c 转交用户最新明确指令：“开始”。
用户此前要求：“好，我们先把第二步给整理一下。”统筹已呈现修订方案后获准开始。

执行范围：GSE314596冻结cluster6，原全入口A/B不改；每患者各≥5，预期16对A671/B215。按患者×A/B原始计数新聚合；原表达过滤/TMM/robust QL edgeR，~patient+group，A−B。主检验及BH为新对比完整非定义可检验全集，排除冻结25marker；旧853/19仅注记。相同全集logFC、不按P/FC截断、固定41集合fgseaSimple1.36.2，seed25390341，nperm10000，minSize5/maxSize500，scoreType std，gseaParam1；全部本轮可检验集合BH。
先实际环境及合成预检，随后一次主模型、算术复核、患者方向/深度诊断和图表/双击HTML。不得试门槛挑显著，不新增临床/蛋白/轨迹。已有蛋白仅并列引用、患者集合分开。冻结对象保留，全部科学结果无论显著与否均交付。此轮仅回答A/B拆分增量，不独自证明新类型或疾病因果。
服务器连接失败按项目一次重试、等待60秒规则；身份/hostkey硬冲突停止。单worker×单内部线程，内存预算预检冻结；一次主模型无并行收益，不启动多模型。
''',encoding='utf-8')
 print('INITIALIZED',RUN)
def probe():
 payload='remote='+repr(REMOTE)+'\n'+r'''import os,json,subprocess,shutil
from pathlib import Path
old=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1')
candidates=[old/'recovery01/full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds',old/'full_input_export_v2/GSE314596_frozen_entry_full_RNA_counts.rds']
paths=[dict(path=str(p),exists=p.exists(),bytes=p.stat().st_size if p.exists() else None) for p in candidates]
code=".libPaths(c('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/Rlib','/home/data/t130627/R_libs',.libPaths()));cat(R.version.string,'\\n');for(p in c('Matrix','edgeR','limma','statmod','fgsea','BiocParallel','jsonlite','digest'))cat(p,if(requireNamespace(p,quietly=TRUE))as.character(packageVersion(p))else 'MISSING',if(requireNamespace(p,quietly=TRUE))find.package(p)else '', '\\n')"
env=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
p=subprocess.run(['/usr/local/bin/Rscript','--vanilla','-e',code],env=env,capture_output=True,text=True,timeout=40)
print(json.dumps(dict(R_exit=p.returncode,stdout=p.stdout,stderr=p.stderr,paths=paths,new_run_exists=Path(remote).exists(),load=os.getloadavg(),cpu=os.cpu_count(),memory=Path('/proc/meminfo').read_text(),disk=shutil.disk_usage(old)._asdict())))
'''
 r=json.loads(dns_retry(payload) if '--dns-retry' in sys.argv else tr.request('ssh01_environment_probe',payload));put(RUN/'receipts/environment_probe.json',r);print(json.dumps(r,indent=2))
def stage():
 probe=json.loads((RUN/'receipts/environment_probe.json').read_text())
 assert probe['R_exit']==0 and not probe['new_run_exists']
 cov=json.loads((RUN/'receipts/local_coverage_check.json').read_text())
 source=next(p['path'] for p in probe['paths'] if p['exists'])
 cfg=dict(task='HUMAN-GSE314596-A-VS-B-RNA-01',patients=cov['patients'],counts_path=source,counts_sha256='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f',seed=25390341,nperm=10000,minSize=5,maxSize=500,resources=dict(workers=1,internal_threads=1,memory_limit_GiB=8,reason='One main paired model; sequential aggregation/fit/GSEA avoids duplicate loading and parallel overhead'),gene_test_background='All newly expression-filtered non-definition genes; exclude frozen25; BH across all tested',old853_fixed19='annotation only; no separate BH',normalization='Unchanged original fit_base: all expressed genes in normalization/dispersion; exclude25 from inferential tests and GSEA rank')
 put(RUN/'inputs/config.json',cfg)
 shutil.copy2(ROOT/'scripts/governance/g314596_ab_rna01.R',RUN/'code/g314596_ab_rna01.R')
 shutil.copy2(Path(__file__),RUN/'code/g314596_ab_rna01_control.py')
 files=[p for d in ['inputs','code'] for p in (RUN/d).iterdir() if p.is_file()]
 records=[dict(path=str(p.relative_to(RUN)).replace('\\','/'),sha256=sha(p),bytes=p.stat().st_size) for p in files]
 put(RUN/'inputs/staged_manifest.json',records)
 files+=[RUN/'inputs/staged_manifest.json',RUN/'AUTHORIZATION.md']
 bundle=[dict(path=str(p.relative_to(RUN)).replace('\\','/'),sha256=sha(p),data=base64.b64encode(p.read_bytes()).decode()) for p in files]
 payload='remote='+repr(REMOTE)+'\nbundle='+repr(bundle)+'\n'+r'''import base64,hashlib,json
from pathlib import Path
root=Path(remote);root.mkdir(exist_ok=False)
for d in ['inputs','code','tables','figures','logs','receipts']:(root/d).mkdir()
for r in bundle:
 p=root/r['path'];b=base64.b64decode(r['data']);assert hashlib.sha256(b).hexdigest()==r['sha256'];p.write_bytes(b)
print(json.dumps(dict(status='STAGED',files=len(bundle),root=str(root))))
'''
 r=json.loads(tr.request('ssh02_stage',payload));put(RUN/'receipts/staged.json',r);print(r)
def existing_input_hashes():
 payload=r'''import json,hashlib
from pathlib import Path
base=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01')
rels=['inputs/cells.csv','inputs/definition.csv','inputs/endpoints.csv','inputs/gene_sets41.json','inputs/counts_source_receipt.json','code/HUMAN_GSE246315_paired_replication_v1b.R','code/HUMAN_GSE246315_FROZEN41_run.R','code/g314596_analysis.R']
rows=[]
for rel in rels:
 p=base/rel
 if p.exists():
  with p.open('rb') as f:h=hashlib.file_digest(f,'sha256').hexdigest()
  rows.append(dict(path=rel,exists=True,bytes=p.stat().st_size,sha256=h))
 else:rows.append(dict(path=rel,exists=False))
print(json.dumps(rows))
'''
 r=json.loads(tr.request('ssh02_readonly_existing_hashes',payload))
 for item in r:
  if item['exists']:item['matches_local_original']=item['sha256']==sha(OLD/item['path'])
 put(RUN/'receipts/existing_remote_input_hashes.json',r)
 print(json.dumps(r,indent=2))
def stage_code_only():
 checked=json.loads((RUN/'receipts/existing_remote_input_hashes.json').read_text())
 assert all(x['exists'] and x['matches_local_original'] for x in checked)
 cov=json.loads((RUN/'receipts/local_coverage_check.json').read_text())
 probe=json.loads((RUN/'receipts/environment_probe.json').read_text())
 cfg=dict(task='HUMAN-GSE314596-A-VS-B-RNA-01',patients_sha256=hashlib.sha256('\n'.join(cov['patients']).encode()).hexdigest(),selected_cells_sha256=sha(RUN/'inputs/selected_cells.csv'),counts_path=next(p['path'] for p in probe['paths'] if p['exists']),counts_sha256='71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f',seed=25390341,nperm=10000,minSize=5,maxSize=500,resources=dict(workers=1,internal_threads=1,memory_limit_GiB=8,reason='One paired model; sequential aggregation/fit/GSEA'),gene_test_background='All newly expression-filtered non-definition genes; exclude25; BH all tested',old853_fixed19='annotation only; no separate BH',normalization='Original fit_base uses all expression-filtered genes for TMM/dispersion; exclude25 from tests/rank')
 put(RUN/'inputs/config.json',cfg)
 script=ROOT/'scripts/governance/g314596_ab_rna01.R';shutil.copy2(script,RUN/'code'/script.name)
 shutil.copy2(Path(__file__),RUN/'code/g314596_ab_rna01_control.py')
 payload='remote='+repr(REMOTE)+'\ncfg='+repr(cfg)+'\nchecked='+repr(checked)+'\nscript_data='+repr(base64.b64encode(script.read_bytes()).decode())+'\nscript_sha='+repr(sha(script))+'\n'+r'''import json,csv,hashlib,base64,shutil
from pathlib import Path
from collections import Counter
old=Path('/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01')
root=Path(remote)
if root.exists():
 assert not (root/'receipts/main_started.json').exists() and not (root/'inputs/config.json').exists()
 fail=root/'preflight';assert json.loads((fail/'exit.json').read_text())['exit']==1
 assert not (root/'preflight_technical_failure01').exists()
 fail.rename(root/'preflight_technical_failure01')
 bad=root/'inputs/selected_cells.csv';bad.rename(root/'logs/selected_cells_BOM_failure_preserved.csv')
else:
 root.mkdir()
 for d in ['inputs','code','tables','figures','logs','receipts']:(root/d).mkdir()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for row in checked:assert sha(old/row['path'])==row['sha256']
names={'code/HUMAN_GSE246315_paired_replication_v1b.R':'code/original_edgeR.R','code/HUMAN_GSE246315_FROZEN41_run.R':'code/original_fgsea.R','code/g314596_analysis.R':'code/original_g314596.R'}
for row in checked:shutil.copy2(old/row['path'],root/names.get(row['path'],row['path']))
b=base64.b64decode(script_data);assert hashlib.sha256(b).hexdigest()==script_sha
(root/'code/g314596_ab_rna01.R').write_bytes(b)
cells=list(csv.DictReader((root/'inputs/cells.csv').open(encoding='utf-8-sig')))
bg=[r for r in cells if r['cd8_partition_reviewed_v1']=='6'];counts={}
for r in bg:counts.setdefault(r['patient_unit'],Counter())[r['layer']]+=1
pts=sorted(p for p,c in counts.items() if c['A']>=5 and c['B']>=5)
assert hashlib.sha256('\n'.join(pts).encode()).hexdigest()==cfg['patients_sha256']
selected=[dict(r,group=r['layer'],library=f'P{pts.index(r["patient_unit"])+1:02d}_{r["layer"]}') for r in bg if r['patient_unit'] in pts and r['layer'] in ['A','B']]
with (root/'inputs/selected_cells.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(selected[0]));w.writeheader();w.writerows(selected)
assert sha(root/'inputs/selected_cells.csv')==cfg['selected_cells_sha256']
with (root/'inputs/planned_patient_counts.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=['patient_unit','A','B','C','U']);w.writeheader();w.writerows([dict(patient_unit=p,**{k:counts[p][k] for k in ['A','B','C','U']}) for p in sorted(counts)])
(root/'inputs/config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2)+'\n')
files=[p for d in ['inputs','code'] for p in (root/d).iterdir() if p.is_file()]
manifest=[dict(path=str(p.relative_to(root)),sha256=sha(p),bytes=p.stat().st_size) for p in files]
(root/'inputs/staged_manifest.json').write_text(json.dumps(manifest,indent=2))
print(json.dumps(dict(status='STAGED_CODE_ONLY_EXISTING_SERVER_DATA_REUSED',patient_data_uploaded=False,selected_cell_identity_sha256=cfg['selected_cells_sha256'],manifest=manifest)))
'''
 compile(payload,'remote_stage_payload','exec')
 r=json.loads(tr.request('ssh06_stage_code_only_BOM_repair',payload));put(RUN/'receipts/staged_code_only.json',r)
 put(RUN/'inputs/staged_manifest.json',r['manifest']);print(r['status'],'patient_data_uploaded=',r['patient_data_uploaded'])
def launch():
 phase=sys.argv[2];assert phase in ['preflight','main']
 payload='remote='+repr(REMOTE)+'\nphase='+repr(phase)+'\n'+r'''import os,json,subprocess,time
from pathlib import Path
root=Path(remote);work=root/phase;assert not work.exists(),'Existing phase: inspect, never relaunch'
if phase=='main':assert json.loads((root/'receipts/preflight.json').read_text())['status']=='PASS'
work.mkdir()
supervisor=work/'supervisor.py'
supervisor.write_text("import os,json,subprocess,time,resource\nfrom pathlib import Path\nw=Path(__file__).resolve().parent\nroot=w.parent\nenv=os.environ.copy();env.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')\nresource.setrlimit(resource.RLIMIT_AS,(8*1024**3,8*1024**3))\ncmd=['/usr/local/bin/Rscript','--vanilla',str(root/'code/g314596_ab_rna01.R'),str(root),w.name]\n(w/'start.json').write_text(json.dumps(dict(time=time.time(),cmd=cmd)))\nwith (w/'stdout.txt').open('wb') as o,(w/'stderr.txt').open('wb') as e:\n p=subprocess.Popen(cmd,env=env,stdout=o,stderr=e,cwd=root)\n (w/'pid.json').write_text(json.dumps(dict(pid=p.pid)))\n rc=p.wait()\nr=resource.getrusage(resource.RUSAGE_CHILDREN)\n(w/'exit.json').write_text(json.dumps(dict(exit=rc,time=time.time(),maxrss_kB=r.ru_maxrss,user_seconds=r.ru_utime,system_seconds=r.ru_stime)))\n")
with (work/'supervisor.stdout').open('xb') as o,(work/'supervisor.stderr').open('xb') as e:p=subprocess.Popen(['python3',str(supervisor)],stdout=o,stderr=e,start_new_session=True,cwd=work)
(work/'launch.json').write_text(json.dumps(dict(supervisor_pid=p.pid,time=time.time())))
print(json.dumps(dict(phase=phase,supervisor_pid=p.pid,status='LAUNCHED')))
'''
 label=sys.argv[3] if len(sys.argv)>3 else 'ssh_launch_'+phase
 r=json.loads(tr.request(label,payload));put(RUN/'receipts'/(label+'.json'),r);print(r)
def status():
 phase=sys.argv[2];label=sys.argv[3]
 payload='remote='+repr(REMOTE)+'\nphase='+repr(phase)+'\n'+r'''import json,base64
from pathlib import Path
root=Path(remote);w=root/phase;r={}
for n in ['start.json','pid.json','exit.json']:
 if (w/n).exists():r[n]=json.loads((w/n).read_text())
for n in ['stdout.txt','stderr.txt','supervisor.stderr']:
 if (w/n).exists():r[n]=(w/n).read_text(errors='replace')[-10000:]
for n in ['preflight.json','DE_complete.json','numeric_complete.json']:
 if (root/'receipts'/n).exists():r[n]=json.loads((root/'receipts'/n).read_text())
print(json.dumps(r))
'''
 r=json.loads(tr.request(label,payload));put(RUN/'receipts'/(label+'.json'),r)
 for n in ['preflight.json','DE_complete.json','numeric_complete.json']:
  if n in r:put(RUN/'receipts'/n,r[n])
 print(json.dumps(r,indent=2))
def collect():
 payload='remote='+repr(REMOTE)+'\n'+r'''import json,base64,hashlib,tarfile,io
from pathlib import Path
root=Path(remote);assert json.loads((root/'main/exit.json').read_text())['exit']==0
buf=io.BytesIO()
with tarfile.open(fileobj=buf,mode='w:gz') as tar:
 for folder in ['tables','receipts','logs','preflight','main']:
  for p in (root/folder).rglob('*'):
   if p.is_file():tar.add(p,arcname=str(p.relative_to(root)))
 for name in ['pseudobulk.rds','model_artifact.rds']:tar.add(root/name,arcname=name)
b=buf.getvalue();print(json.dumps(dict(bytes=len(b),sha256=hashlib.sha256(b).hexdigest(),data=base64.b64encode(b).decode())))
'''
 r=json.loads(tr.request('ssh_collect_outputs',payload));b=base64.b64decode(r.pop('data'));assert hashlib.sha256(b).hexdigest()==r['sha256']
 (RUN/'remote_outputs.tar.gz').write_bytes(b)
 import tarfile,io
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as tar:
  for member in tar.getmembers():
   dest=RUN/member.name;assert dest.resolve().is_relative_to(RUN.resolve()) and member.isfile()
   bb=tar.extractfile(member).read()
   if dest.exists():
    if dest.read_bytes()!=bb:
     dest=RUN/'remote_receipts'/member.name;dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(bb)
   else:dest.parent.mkdir(parents=True,exist_ok=True);dest.write_bytes(bb)
 put(RUN/'receipts/collection.json',r);print('COLLECTED',r)
def final_check():
 payload='remote='+repr(REMOTE)+'\n'+r'''import json,hashlib,base64
from pathlib import Path
root=Path(remote);pid=json.loads((root/'main/pid.json').read_text())['pid'];proc=Path('/proc')/str(pid)/'cmdline'
cmd=proc.read_bytes().decode().replace('\x00',' ') if proc.exists() else ''
checks=[]
manifest=json.loads((root/'inputs/staged_manifest.json').read_text())
for r in manifest:
 p=root/r['path'];h=hashlib.sha256(p.read_bytes()).hexdigest();checks.append(dict(path=r['path'],sha256=h,unchanged=h==r['sha256']))
failed=[]
for p in (root/'preflight_technical_failure01').glob('*'):
 if p.is_file():failed.append(dict(path=str(p.relative_to(root)),data=base64.b64encode(p.read_bytes()).decode()))
r=dict(status='STOPPED_COMPLETE',task_process_running=str(root/'code/g314596_ab_rna01.R') in cmd,exit=json.loads((root/'main/exit.json').read_text()),staged_checks=checks,preserved_failed_logs=failed)
assert not r['task_process_running'] and r['exit']['exit']==0 and all(x['unchanged'] for x in checks)
print(json.dumps(r))
'''
 r=json.loads(tr.request('ssh10_final_process_inputs',payload));failed=r.pop('preserved_failed_logs')
 for f in failed:
  p=RUN/f['path'];p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(base64.b64decode(f['data']))
 put(RUN/'receipts/final_remote_check.json',r);print('FINAL_REMOTE_PASS',len(r['staged_checks']),'hashes; process stopped; preserved failed logs',len(failed))
if __name__=='__main__':globals()[sys.argv[1]]()
