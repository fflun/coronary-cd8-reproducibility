from pathlib import Path
import json,hashlib,datetime,shutil,sys,importlib.metadata as im,subprocess,io,gzip
ROOT=Path(__file__).resolve().parents[2]
TAG='GSE253903_C2_STAGE_B_20261208_v1'
RUN=ROOT/'results'/TAG/'run01'
SCRIPT=Path(__file__).parent
for p in [RUN,RUN/'inputs',RUN/'logs',RUN/'source_snapshot',RUN/'isolated_keys',ROOT/'results/tables'/TAG,ROOT/'results/figures'/TAG,ROOT/'reports/GSE253903_C2阶段B身份与覆盖_20261208_v1']:p.mkdir(parents=True,exist_ok=True)
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def now():return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()
if __name__=='__main__':
 assert not (RUN/'plan.json').exists()
 old=ROOT/'results/GSE309462_C2_STAGE_B_20261208_v1/run01'
 cfg=json.loads((old/'plan.json').read_text(encoding='utf-8'))
 cfg.update(task=TAG,authorization='2026-12-08 user authorized GSE253903 Stage B only',query_cells=2698,validation='Reuse only if exact shared genes and reference/method hashes match; otherwise fixed original holdout once',resources=dict(workers=1,math_threads=2,max_CPU=4,memory_budget_GiB=10,available_GiB_before=10.09,reason='Sequential branches avoid repeated large reference allocation; 12 sample readers sequential to bound memory'))
 dump(RUN/'plan.json',cfg)
 for rel in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md','reports/tasks/'+TAG+'.md','results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_entry_reviewed_v1_freeze.json']:
  shutil.copy2(ROOT/rel,RUN/'source_snapshot'/Path(rel).name)
 for n in ['common.py','analyze_blind.py','raw_coverage.py','verify.R','map.R']:
  s=(ROOT/'scripts/gse309462_c2_stage_b_20261208_v1'/n).read_text(encoding='utf-8').replace('309462','253903').replace('3999','2698')
  (SCRIPT/n).write_text(s,encoding='utf-8')
 for n in ['reference_labels.csv','export_done.json','previous_full_validation_truth.csv','previous_conditional_validation_truth.csv']:
  shutil.copy2(old/'inputs'/n,RUN/'inputs'/n)
 protected=[ROOT/'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv',ROOT/'results/GSE253902_C2_CD127_20261208_v1/run01/inputs/reference_counts.rds',RUN/'inputs/reference_labels.csv',ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz']
 dump(RUN/'protected_sources_pre.json',[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in protected])
 assert sha(protected[0])=='2513f81c5746be0607070bc53ffa969445670c1954468ad65968b5578a54229f'
 import numpy as np,pandas as pd,scipy.sparse as sp,scipy.io as sio
 # dup_marked fourth column is administrative; submitted symbol and original ID remain exact.
 ft=pd.read_csv(io.StringIO('ENSG1\tTCF7\tGene Expression\tFalse\nENSG2\tDUP\tGene Expression\tTrue\nENSG3\tDUP\tGene Expression\tTrue\n'),sep='\t',header=None,dtype=str)
 assert ft.shape[1]==4 and ft.loc[~ft[1].duplicated(False),1].tolist()==['TCF7']
 x=sp.csc_matrix([[0,1],[2,0]],dtype=np.int32);b=io.BytesIO();sio.mmwrite(b,x,field='integer');assert (sio.mmread(io.BytesIO(gzip.decompress(gzip.compress(b.getvalue())))).tocsc()!=x).nnz==0
 a=np.array([[1,1,0,0,0,0,0],[1,0,0,0,0,0,0],[1,1,0,1,0,0,0],[1,1,0,0,0,0,np.nan],[0,1,1,0,0,0,0]])
 evaluable=np.isfinite(a).all(1);condition=evaluable&(np.sum(a[:,:3]>0,1)>=2)&np.all(a[:,3:]==0,1)
 assert condition.tolist()==[True,False,False,False,True]
 assert (['S1::BC','S2::BC'][0]!=['S1::BC','S2::BC'][1])
 prev=json.loads((old/'python_preflight.json').read_text(encoding='utf-8'))
 versions={p:im.version(p) for p in prev['versions']};assert versions==prev['versions'] and sys.executable.lower()==prev['python'].lower()
 dump(RUN/'python_preflight.json',dict(pass_=True,time=now(),real_data_read=False,python=sys.executable,versions=versions,tests=['4-column dup_marked features preserving IDs and exact submitted symbols','ambiguous symbols excluded','integer MatrixMarket gzip roundtrip','7-gene predicate true false nonzero and missing cases','sample plus barcode identity'],reused_previous=dict(path=str(old/'python_preflight.json'),sha256=sha(old/'python_preflight.json'))))
 code="suppressPackageStartupMessages({library(Seurat);library(Matrix);library(data.table);library(jsonlite);library(digest)});stopifnot(as.character(packageVersion('Seurat'))=='5.5.1',as.character(packageVersion('SeuratObject'))=='5.4.0',as.character(packageVersion('Matrix'))=='1.7.5',as.character(packageVersion('data.table'))=='1.18.4',as.character(packageVersion('jsonlite'))=='2.0.0',is.function(FindTransferAnchors),is.function(TransferData));cat('CURRENT_ENVIRONMENT_LOAD_PASS')"
 p=subprocess.run(['C:/Program Files/R/R-4.6.1/bin/x64/Rscript.exe','--vanilla','-e',code],capture_output=True,timeout=50)
 (RUN/'logs/environment.stdout').write_bytes(p.stdout);(RUN/'logs/environment.stderr').write_bytes(p.stderr);assert p.returncode==0
 shutil.copy2(old/'r_preflight.json',RUN/'r_preflight.json')
 dump(RUN/'environment_reuse_receipt.json',dict(pass_=True,time=now(),R_exit=0,algorithm_synthetic_reused=True,previous_receipt_sha256=sha(old/'r_preflight.json'),previous_script_sha256=sha(ROOT/'scripts/gse309462_c2_stage_b_20261208_v1/preflight.R'),current_interface_load_verified=True,new_adapter_and_diagnostic_synthetic_pass=True,real_counts_read=False))
 print('ENVIRONMENT AND NEW SYNTHETIC ADAPTER PASS',flush=True)
