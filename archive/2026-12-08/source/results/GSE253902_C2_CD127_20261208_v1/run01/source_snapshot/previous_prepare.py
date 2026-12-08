from pathlib import Path
import json,hashlib,sys
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/COSMX_REFERENCE_20261207_v1/run01';TAB=ROOT/'results/tables/COSMX_REFERENCE_20261207_v1'
assert json.loads((RUN/'local_preflight.json').read_text())['pass']
assert json.loads((RUN/'inputs/preflight.json').read_text())['pass']
md=pd.read_csv(RUN/'inputs/reference_metadata.csv');f=pd.read_csv(ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz')
assert len(f)==15973 and f.barcode.isin(md.barcode).all() and not md.barcode.duplicated().any()
md['label']=md.original_T_subtype.fillna('NK')
md.loc[md.label.str.startswith('CD8_'),'label']='CD8_like_not_in_pure_reference'
mp=f.set_index('barcode').refined_6state.to_dict();cl=f.set_index('barcode').new_cluster.to_dict()
md['pure_cd8']=md.barcode.isin(mp)
md.loc[md.pure_cd8,'label']=md.loc[md.pure_cd8,'barcode'].map(mp)
md.loc[md.barcode.map(cl).eq('LUO_V1_C2'),'label']='C2'
assert (md.label=='C2').sum()==2153
md.to_csv(RUN/'inputs/reference_labels.csv',index=False)
md.groupby(['label','sample_batch']).size().rename('cells').reset_index().to_csv(TAB/'T01_reference_label_by_sample.csv',index=False)
old=ROOT/'results/COSMX_C2_LUO_20261205_v1/run01/inputs';genes=pd.read_csv(RUN/'inputs/reference_genes.csv').gene.tolist()
samples=['Severe_S496626','Moderate_S496624','Mild_S496622'];frames=[];metas=[]
for name in samples:
 x=pd.read_csv(old/f'{name}_T_context_counts.csv.gz').set_index('cell_key');m=pd.read_csv(old/f'{name}_blind_metadata.csv').set_index('cell_key');assert x.index.equals(m.index)
 m['sample']=name;m['measured_bio_UMI']=x.sum(axis=1);m['shared_panel_UMI']=x[genes].sum(axis=1)
 frames.append(x[genes]);metas.append(m)
x=pd.concat(frames);m=pd.concat(metas);x.to_csv(RUN/'inputs/query_counts.csv.gz');m.to_csv(RUN/'inputs/query_blind_metadata.csv')
coverage=pd.DataFrame({'query_gene':frames[0].columns});full=pd.read_csv(old/'Severe_S496626_T_context_counts.csv.gz',nrows=0).columns[1:]
pd.DataFrame({'query_gene':full,'in_reference':full.isin(genes)}).to_csv(TAB/'T02_exact_gene_coverage.csv',index=False)
exclude=['ACTA2','ACTG2','TAGLN','MYH11','CNN1','MYL9','TPM2','COL1A1','COL1A2','COL3A1','COL4A1','COL4A2','COL6A1','COL6A2','COL6A3','DCN','LUM','RGS5','PDGFRB','VWF','PECAM1','CLDN5','EMCN','KDR','PLVAP']
(RUN/'inputs/excluded_dimension_features.txt').write_text('\n'.join(exclude)+'\n')
donors=sorted(md.sample_batch.unique());heldout=donors[::4]
config={'seed':20261207,'dims':30,'nfeatures':800,'scale_factor':10000,'holdout_donors':heldout,'holdout_max_cells_per_label_per_donor':80,'query_target_UMI':int(m.loc[m.is_Strict_CD8.eq(1),'shared_panel_UMI'].median()),'confidence_threshold':0.5,'confidence_note':'descriptive conventional anchor score cutoff fixed before regional read; not calibrated probability; show all-score predictions as primary count and >=0.5 subset for confidence','reference_cells':len(md),'reference_C2':int((md.label=='C2').sum()),'shared_genes':len(genes),'strict_cd8':m.groupby('sample').is_Strict_CD8.sum().to_dict(),'R_parameters':{'reduction':'pcaproject','normalization':'LogNormalize','k.anchor':5,'k.filter':None,'k.score':30,'k.weight':50,'sd.weight':1,'l2.norm':True,'n.trees':50,'nn.method':'annoy'},'feature_exclusion_reason':'contractile/ECM/endothelial spillover removed only from mapping dimensions; all cells and original counts retained'}
(RUN/'mapping_config.json').write_text(json.dumps(config,indent=2),encoding='utf-8');print(json.dumps(config,indent=2))
