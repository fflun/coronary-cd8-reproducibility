from common import *
import shutil,sys,platform,ctypes,importlib.metadata as im
import numpy as np,pandas as pd,scipy
from scipy import stats
import matplotlib
assert not (RUN/'plan.json').exists(),'Existing run: reconcile, do not overwrite'
syn=np.array([.4,.6,.8,.7,.5,.9]);assert stats.ttest_1samp(syn,0).pvalue<.01
assert len(np.unique([f'{p}|AA-1' for p in ['p1','p2']]))==2
z=pd.DataFrame({'x':[0,1],'y':[np.nan,3]});z.to_csv(RUN/'synthetic.csv.gz',index=False);assert pd.read_csv(RUN/'synthetic.csv.gz').x.tolist()==[0,1]
versions={p:im.version(p) for p in ['numpy','pandas','scipy','matplotlib']}
dump(RUN/'python_preflight.json',dict(pass_=True,real_study_data_read=False,python=sys.executable,versions=versions))
cfg={'date':'2026-12-08','authorization':'User: 启动这一项分析; align with published methods and routine exploratory scale. Existing GSE253902 cohort only.',
'method':'Seurat published anchor label transfer, PCA projection, explicit routine settings; adapt validated project scripts. This is method transfer, not Luo full original code reproduction.',
'sources':['https://satijalab.org/seurat/articles/integration_mapping','https://satijalab.org/seurat/reference/findtransferanchors','https://doi.org/10.1016/j.cell.2019.05.031','https://pubmed.ncbi.nlm.nih.gov/38385291/'],
'seed':20261208,'dims':30,'nfeatures':2000,'scale_factor':10000,'k_anchor':5,'k_score':30,'k_weight':50,'n_trees':50,
'reference':'Frozen GSE314596 T/NK parent counts: all13777 available genes,45820 cells; frozen15973 CD8 labels, C2=2153. Other T/NK and naive/Tcm competitors retained. No ADT feature enters anchors.',
'query':'Frozen six-patient L_clear1326; primary protein comparison also inherits existing CD4 CLR<1.5. No CD127-driven gate and no new lineage gate.',
'entry_note':'Preserve frozen strict CD8 entry for this bounded state-transfer task; does not claim to reproduce all parent-cell selection or recover CD8 RNA-dropout cells.',
'feature_plan':'Exact unique shared RNA symbols, reference VST2000 HVGs, no spatial-specific stromal blacklists; missing features recorded, not filled as measured zeros.',
'labels':'C2 vs GZMK vs Cytotoxic/ISG/Proliferating plus full T/NK competing states. Frozen C2a/b combined as C2; not forcing resolution of naive versus functional stemness.',
'confidence':0.5,'confidence_use':'Primary correspondence retains best RNA-label transfer score>=0.5; below0.5 remains low-confidence. Show all winners as a single sensitivity. Scores not calibrated probabilities.',
'validation':'One donor-heldout validation using previous seven donor IDs, shared genes and original scRNA depth; report errors and competing labels. Not an independent carotid truth set. No forced low-depth spatial thinning.',
'holdout_donors':['GSE314596_WashU1','GSE314596_sample14','GSE314596_sample20','GSE314596_sample25','GSE314596_sample36','GSE314596_sample43','GSE314596_sample48'],
'holdout_max_cells_per_label_per_donor':80,
'identity_then_protein':'Freeze RNA predictions, observed marker evidence and per-patient counts before comparing CD127; existing historical CD127 result known, so this is retrospective external corroboration, not prospective blinded validation.',
'primary_comparison':'Within each patient mean measured CD127 CLR in mappedC2 minus mappedGZMK; paired t test on patient differences,95% t CI; exact sign-flip as companion, leave-one-patient effect/direction. No symptom grouping test.',
'min_cells_per_state':5,'minimum_note':'Reuse prior GSE253902 patient-direction threshold5; smaller groups shown descriptively. Main coronary>=8 shown once as a denominator sensitivity, not outcome selection.',
'ADT':'Reuse frozen per-cell CLR across274 non-isotype proteins, verify against raw values and native Seurat implementation. No imputed proteins, no alternative normalization fishing.',
'supplementary':'Primary>=0.5 versus all-winner assignments;>=8-cell eligibility; frozen background-adjusted CD127 if available as descriptive technical context only; RNA IL7R and other measured proteins as supplementary FDR family, not additional primary endpoints.',
'resources':{'local_math_threads':2,'local_workers':1,'local_memory_budget_GiB':16,'remote_export_threads':2,'remote_export_memory_budget_GiB':8,'parallelism':'Remote bounded reference export and local synthetic/preparation may overlap; mapping/identity/protein have sequential scientific dependency. Avoid duplicate large references.'},
'stop':'Input SHA/key mismatch, unavailable RNA/ADT pairing, missing coreidentity or CD127, exhausted connection budget. Poor mapping or insufficient cells is a scientific result; no threshold relaxation.',
'frozen_outputs':'No original dataset, label, original statistic, closedGSE190570 or oldPPT modification.'}
dump(RUN/'plan.json',cfg)
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/'source_snapshot'/n)
for n in ['map.R','local_preflight.R','prepare.py']:
 p=ROOT/'scripts/cosmx_reference_20261207_v1'/n;shutil.copy2(p,RUN/'source_snapshot'/('previous_'+n))
dump(RUN/'environment_probe_note.json',{'base_python_probe':'Base Python lacked scipy metadata; reused existing validated C2_CD127 task venv, no package installs or upgrades.'})
print('PLAN_FROZEN; PYTHON_SYNTHETIC_PREFLIGHT_PASS',versions,flush=True)
