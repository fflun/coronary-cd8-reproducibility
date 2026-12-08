from common import *
import shutil,sys,importlib.metadata as im
import numpy as np,pandas as pd,scipy.sparse as sp,scipy.io as sio,gzip,io,tarfile
assert not (RUN/'plan.json').exists(),'Existing run: reconcile'
old=ROOT/'results/GSE253902_C2_CD127_20261208_v1/run01'
cfg=json.loads((old/'conditional_CD8/plan.json').read_text(encoding='utf-8'))
cfg={k:cfg[k] for k in ['seed','dims','nfeatures','scale_factor','k_anchor','k_score','k_weight','n_trees','holdout_donors','holdout_max_cells_per_label_per_donor']}
cfg.update(task=TAG,authorization='User accepted Stage A, selected GSE309462 and authorized Stage B only',query_cells=3999,reference_cells=45820,reference_CD8=15973,reference_C2=2153,confidence=0.5,candidate_thresholds=[8,10],stage_C_authorized=False,blind='No disease column in computation; stable anonymous patient IDs. Historical groups previously known.',resources=dict(workers=1,math_threads=2,max_CPU=4,memory_budget_GiB=10,reason='Local available RAM approximately 10.6GiB at preflight; sequential references avoid duplicate loading; fail if insufficient.'),gene_universe='Full 13777-gene frozen T/NK parent export, NOT old 13762-gene query intersection. Full parent export manifest/source hash retained. C2-only14275 RNA export is not full T/NK and will not substitute reference.',validation='New shared-gene space differs; one fixed-donor, fixed-query validation per branch, same previous holdout queries, no tuning.',stop='Complete Stage B and stop; insufficient coverage is deliverable, no fallback or Stage C')
dump(RUN/'plan.json',cfg)
for s in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md','reports/tasks/GSE309462_C2_STAGE_B_20261208_v1.md']:
 p=ROOT/s;shutil.copy2(p,RUN/'source_snapshot'/p.name)
for n in ['reference_labels.csv','export_done.json']:
 shutil.copy2(old/'inputs'/n,RUN/'inputs'/n)
for branch in ['', 'conditional_CD8/']:
 shutil.copy2(old/(branch+'validation_truth.csv'),RUN/'inputs'/('previous_'+('conditional_' if branch else 'full_')+'validation_truth.csv'))
shutil.copy2(ROOT/'scripts/gse253902_c2_20261208_v1/preflight.R',SCRIPT/'preflight.R')
# Actual synthetic archive/read, unique-symbol and sample/barcode pairing chain.
x=sp.csc_matrix([[0,2],[4,0],[1,3]],dtype=np.int64); b=io.BytesIO();sio.mmwrite(b,x,field='integer')
z=gzip.compress(b.getvalue()); a=sio.mmread(io.BytesIO(gzip.decompress(z))).tocsc();assert (a!=x).nnz==0
ft=pd.DataFrame({'id':['id1','id2','id3'],'symbol':['A','B','B']}); assert ft.loc[~ft.symbol.duplicated(False),'symbol'].tolist()==['A']
keys=pd.DataFrame({'sample':['S1','S2'],'barcode':['same','same']});assert (keys['sample']+'::'+keys.barcode).nunique()==2
dump(RUN/'python_preflight.json',dict(pass_=True,time=now(),real_data_read=False,python=sys.executable,versions={p:im.version(p) for p in ['numpy','pandas','scipy','matplotlib']},tests=['integer sparse gz MatrixMarket roundtrip','exclude ambiguous duplicate symbols','sample plus barcode unique key']))
protected=[ROOT/'results/tables/HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01_CD8_core_v1.csv',old/'inputs/reference_counts.rds',old/'inputs/reference_labels.csv',old/'inputs/export_done.json',ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz']
dump(RUN/'protected_sources_pre.json',[dict(path=str(p),sha256=sha(p),bytes=p.stat().st_size) for p in protected])
assert sha(old/'inputs/reference_counts.rds')==json.loads((old/'inputs/export_done.json').read_text(encoding='utf-8'))['counts_sha256']
print('PLAN FROZEN; PYTHON SYNTHETIC PREFLIGHT PASS',flush=True)
