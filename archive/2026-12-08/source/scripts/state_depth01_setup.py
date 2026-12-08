from pathlib import Path
import json,csv,hashlib,shutil,datetime
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parents[1];W=R/'results/HUMAN_CD8_STATE_DEPTH_01_v1';V=R/'reports/planning/HUMAN_CD8_STATE_DEPTH_EXECUTION_REVIEW_01_v2'
assert not W.exists(),'Inspect existing run before resuming'
for x in ['inputs','code','receipts','logs','tables','reports','figures','adt']:(W/x).mkdir(parents=True,exist_ok=True)
seen={}
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def source(p):
 p=R/p;assert p.is_file(),p;seen[p.relative_to(R).as_posix()]=sha(p);return p
def rd(p,**kw):return pd.read_csv(source(p),**kw)
def put(n,x):(W/n).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
for p in V.iterdir():
 if p.is_file():source(p.relative_to(R));shutil.copyfile(p,W/'inputs'/('REVIEW_'+p.name))
for n in ['PROJECT_CURRENT.md','STATUS.md']:shutil.copyfile(R/n,W/'inputs'/('ADMIN_BEFORE_'+n))
inp=rd(str(V.relative_to(R))+'/INPUT_VERSIONS.csv').fillna('')
spec=inp.to_dict('records');put('inputs/COHORTS.json',spec)
covpath='results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1/tables/STAGE2_existing_formal_cell_covariates.csv'
cells=rd(covpath);assert len(cells)==9710
depth=cells.groupby(['cohort','patient_unit','arm'],sort=False).agg(n_cells=('cell_key','size'),median_cell_UMI=('UMI','median'),total_UMI=('UMI','sum'),median_nFeature=('nFeature','median')).reset_index()
depth['log2_medianUMI']=np.log2(depth.median_cell_UMI)
depth['depth_log2_medianUMI']=depth.log2_medianUMI-depth.groupby(['cohort','patient_unit']).log2_medianUMI.transform('mean')
assert np.isfinite(depth.depth_log2_medianUMI).all()
old=rd('results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1/tables/STAGE2_patient_arm_depth_summary.csv')
check=depth.merge(old,on=['cohort','patient_unit','arm'],validate='one_to_one',suffixes=('','_old'))
assert (check.n_cells==check.n_cells_old).all() and (check.median_cell_UMI==check.UMI_median).all()
depth.to_csv(W/'inputs/DEPTH_LIBRARY_METADATA.csv',index=False,encoding='utf-8-sig')
for c in spec:
 for k in ['rank_path','counts_path','saved_model_path','existing_main_program']:
  if c[k]:source(c[k])
base='results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/'
for n in ['primary/all_gene_effects.csv','primary/library_QC.csv','primary/design_matrix.csv','primary/parameters_before_fit.json']:source(base+n)
for co in ['GSE246315','GSE314596']:
 source('results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/inputs/'+co+'/filter_ledger.csv')
source('results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/tables/filter_ledger.csv')
for p in ['results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/paired_core.R','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/ifn_sensitivity.R','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/cai_runGSEA_adapted.R','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R']:
 shutil.copyfile(source(p),W/'code'/Path(p).name)
sets='reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1/PROPOSED_SENSITIVITY_SETS.json'
shutil.copyfile(source(sets),W/'inputs/SIX_SETS.json')
assert sha(W/'inputs/SIX_SETS.json')=='fbf40df53d3d6be708a6e1a35c45cdfe6fa7e80fe16162fff5a061b48d46f9ec'
# Exact frozen formal-member union: no new gate, score, or positive definition.
pb='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/'
g=rd(pb+'tables/cell_backgrounds.csv.gz');m=rd(pb+'inputs/cells.csv');qc=rd(pb+'tables/TR_Tcm_library_QC.csv')
pr=m.merge(g[['cell_key','TR_Tcm']],on='cell_key',validate='one_to_one')
pr=pr[pr.TR_Tcm&pr.patient_unit.isin(qc.patient_unit)].copy();pr['arm']=np.where(pr.is_AB,'candidate','reference');pr['background']='PROTEIN_TR_TCM'
actual=pr.groupby(['patient_unit','arm']).size().to_dict();assert actual==qc.set_index(['patient_unit','arm']).n_cells.to_dict()
assert (pr.arm=='candidate').sum()==98 and (pr.arm=='reference').sum()==345
rna=cells[cells.cohort=='GSE314596'].copy();rna['background']='RNA_P16'
members=pd.concat([rna[['cell_key','patient_unit','arm','background']],pr[['cell_key','patient_unit','arm','background']]],ignore_index=True)
assert len(members)==1302+443
members.to_csv(W/'inputs/ADT_FORMAL_MEMBERSHIPS.csv',index=False,encoding='utf-8-sig')
cl=rd(pb+'remote/export02/target_CLR.csv.gz');union=members[['cell_key','patient_unit','arm']].drop_duplicates()
assert union.cell_key.is_unique
union=union.merge(cl[['cell_key','source_cell_key','sampleID','patient_unit']],on=['cell_key','patient_unit'],validate='one_to_one',how='left')
assert union.source_cell_key.notna().all()
den=rd('results/HUMAN_GSE314596_ADT_RNA_01_v1/remote/prepare01/all_ADT_depth_denominator.csv.gz')
union=union.merge(den[['source_cell_key','CLR_denominator']],on='source_cell_key',validate='one_to_one',how='left');assert union.CLR_denominator.notna().all()
union.to_csv(W/'inputs/ADT_TARGET_UNION.csv',index=False,encoding='utf-8-sig')
source(pb+'remote/export02/export_receipt.json')
for oldroot in ['results/HUMAN_CD8_RNA_IFN_SIXSET_01_v1','results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1']:
 for p in (R/oldroot).rglob('*'):
  if p.is_file():seen[p.relative_to(R).as_posix()]=sha(p)
put('inputs/PROTECTED_HASHES.json',seen)
cfg=dict(task='HUMAN-CD8-STATE-DEPTH-01',approved=True,status='APPROVED_EXECUTION',approved_modules=['four RNA single-D models','within-cohort6 planned BH','FAS.1 exact formal union export and description'],
 model='~patient_unit+candidate_status+depth_log2_medianUMI',depth='patient-centered log2 median full-gene single-cell UMI',
 patient_pairs=[7,8,16,8],fit_features=[864,3460,1170,6083],rank_features=[853,3447,1159,6064],min_df=5,
 BH_n=6,fgsea=dict(seed=25390341,nperm=10000,minSize=5,maxSize=500,scoreType='std',gseaParam=1,workers=1),
 no_new_gene_BH=True,no_new_state_score=True,no_matching=True,no_new_gate=True,ADT_field='FAS.1',ADT_union_cells=len(union),
 ADT_source='/home/data/t130627/coronary_Tcell/atlas/results/HUMAN_GSE314596_ADT_RNA_01_v1/inventory/bounded_nonRNA_layers.rds',ADT_source_sha256='1321f6d43947d21f5fffbaac81eaff377945d788c527de2a9edee1f03ea7c3af',
 resources=dict(workers=1,threads=1,planned_CPU_ceiling=2,planned_memory_GB=8),started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
put('inputs/RUN_CONFIG.json',cfg)
put('receipts/SETUP.json',dict(status='PASS',source_files=len(seen),formal_RNA_cells=9710,protein_members=443,ADT_union_cells=len(union),formal_models_started=0))
shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
print(json.dumps(dict(status='SETUP_PASS',protected=len(seen),ADT_union=len(union)),ensure_ascii=False))
