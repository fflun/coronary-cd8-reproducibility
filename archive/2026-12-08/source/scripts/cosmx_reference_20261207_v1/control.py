"""Bounded export and local provenance for already authorized reference mapping."""
from pathlib import Path
import sys,json,hashlib,importlib.util,base64,tarfile,io,shutil,datetime
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/COSMX_REFERENCE_20261207_v1/run01'
SCRIPT=Path(__file__).parent
REMOTE='/home/data/t130627/coronary_Tcell/atlas/results/COSMX_REFERENCE_20261207_v1/run01'
for p in [RUN,RUN/'logs',RUN/'inputs',RUN/'source_snapshot',ROOT/'results/tables/COSMX_REFERENCE_20261207_v1',ROOT/'results/figures/COSMX_REFERENCE_20261207_v1',ROOT/'reports/CD127前置与空间参考映射_20261207_v1/build',ROOT/'reports/CD127前置与空间参考映射_20261207_v1/output']:p.mkdir(parents=True,exist_ok=True)
spec=importlib.util.spec_from_file_location('transport',ROOT/'scripts/luo_author_code_v1/transport.py');t=importlib.util.module_from_spec(spec);spec.loader.exec_module(t);t.RUN=RUN
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def req(tag,s,timeout=90):return json.loads(t.request(tag,s,timeout))
action=sys.argv[1]
if action=='init':
 import csv,gzip
 assert not (RUN/'plan.json').exists()
 plan={'authorization':'2026-12-07 CD127 main result first; composition/background supplementary; spatial reference mapping first. Existing cohorts only.', 'method':'Seurat FindTransferAnchors pcapi projection and TransferData, task-specific explicit parameters; frozen full T/NK reference with frozen pure CD8 six states replacing matching rows. No new C2 labels in reference.', 'identity_blinding':'no region or coordinates supplied to mapping; freeze prediction and evidence before reading frozen regions','entry':'all original QC-passed T-context for diagnostic mapping, original Strict_CD8=369/43/8 for primary summary; no cell deletion','features':'exact shared measured genes; remove contractile/ECM/endothelial contamination genes from dimensional features only, retain raw data and report; reference HVG select, never select based on region contrast','validation':'hold out whole donors in reference, reduce reference query to CosMx panel and query-like depth; report C2 precision/recall and competing labels; confidence scores are not calibrated probabilities','reporting':'C2-like reference predictions distinguished from confirmed stem-like function; nominal spatial cell-level tests descriptive within one donor, not patient replication','resources':{'local_processes':1,'math_threads':2,'memory_budget_GiB':8,'remote_processes':1,'remote_threads':2,'remote_memory_budget_GiB':8,'parallelism':'independent slide preparation concurrent; mapping and regional evidence sequential'},'freeze':'old objects, cells, annotation, region geometry and prior PPT immutable'}
 dump(RUN/'plan.json',plan)
 manifest=[]
 for p in [ROOT/'AGENTS.md',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md',ROOT/'results/LUO_TNK_PARENT_v1/run01/collected_final/context_metadata.csv',ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz',ROOT/'reports/C2主线汇报与定义对齐_20261205_v1/output/冠脉Stemlike_CD8_C2主线核对版_20261205.pptx']+list((ROOT/'results/COSMX_C2_LUO_20261205_v1/run01/inputs').glob('*')):
  manifest.append({'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size})
 for p in [ROOT/'AGENTS.md',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md']:shutil.copy2(p,RUN/'source_snapshot'/p.name)
 dump(RUN/'input_manifest.json',manifest)
 with gzip.open(ROOT/'results/COSMX_C2_LUO_20261205_v1/run01/inputs/Severe_S496626_T_context_counts.csv.gz','rt') as f:genes=next(csv.reader(f))[1:]
 (RUN/'inputs/query_genes.txt').write_text('\n'.join(genes)+'\n')
 print('Initialized independent task; frozen inputs hashed')
elif action=='export_start':
 rcode=(SCRIPT/'remote_export.R').read_text();genes=(RUN/'inputs/query_genes.txt').read_text()
 code=f'''import pathlib,subprocess,json,os
p=pathlib.Path({REMOTE!r})
assert not p.exists(), 'Remote task already exists: reconcile, do not restart'
p.mkdir(parents=True)
(p/'remote_export.R').write_text({rcode!r})
(p/'query_genes.txt').write_text({genes!r})
mem={{}}
for line in pathlib.Path('/proc/meminfo').read_text().splitlines():
 if line.startswith(('MemTotal:','MemAvailable:')):mem[line.split(':')[0]]=int(line.split()[1])
assert mem['MemAvailable']>10*1024*1024, 'Insufficient free memory for bounded export'
(p/'resource_receipt.json').write_text(json.dumps(dict(mem_kb=mem,load=os.getloadavg(),cpu=os.cpu_count())))
env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2')
f=open(p/'export.log','wb')
job=subprocess.Popen(['Rscript','remote_export.R'],cwd=p,stdout=f,stderr=subprocess.STDOUT,env=env,start_new_session=True)
(p/'pid.json').write_text(json.dumps(dict(pid=job.pid)))
print(json.dumps(dict(pid=job.pid,remote=str(p),resource=mem)))
'''
 dump(RUN/'remote_launch.json',req('01_export_start',code));print((RUN/'remote_launch.json').read_text())
elif action=='status':
 code=f'''import pathlib,json,os
p=pathlib.Path({REMOTE!r});out={{'files':{{f.name:f.stat().st_size for f in p.iterdir() if f.is_file()}},'tail':(p/'export.log').read_text()[-4500:]}}
for name in ['preflight.json','export_done.json','export_failed.json']:
 if (p/name).exists():out[name]=json.loads((p/name).read_text())
print(json.dumps(out))'''
 label='02_status_'+datetime.datetime.now().strftime('%H%M%S');r=req(label,code);dump(RUN/'remote_status.json',r);print(json.dumps(r,ensure_ascii=False))
elif action=='download':
 code=f'''import pathlib,json,tarfile,io,base64,hashlib
p=pathlib.Path({REMOTE!r});assert (p/'export_done.json').exists()
buf=io.BytesIO()
with tarfile.open(fileobj=buf,mode='w:gz') as z:
 for name in ['reference.mtx','reference_genes.csv','reference_metadata.csv','reference_all_genes.csv','preflight.json','export_done.json','sessionInfo.txt','resource_receipt.json']:z.add(p/name,arcname=name)
b=buf.getvalue();print(json.dumps(dict(sha256=hashlib.sha256(b).hexdigest(),bytes=len(b),payload=base64.b64encode(b).decode())))'''
 r=req('03_download',code,180);b=base64.b64decode(r.pop('payload'));assert hashlib.sha256(b).hexdigest()==r['sha256']
 (RUN/'reference_export.tar.gz').write_bytes(b)
 with tarfile.open(fileobj=io.BytesIO(b),mode='r:gz') as z:
  for m in z.getmembers():assert '/' not in m.name and '\\' not in m.name
  z.extractall(RUN/'inputs',filter='data')
 dump(RUN/'reference_download.json',r);print(r)
else:raise ValueError(action)
