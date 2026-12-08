from common import *
import numpy as np,pandas as pd,scipy.io as sio,gzip
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
assert (RUN/'mapping_done.json').exists()
assert not (RUN/'threshold_lock.json').exists(),'Do not rerun after unblinding'
md=pd.read_csv(RUN/'inputs/query_blind_metadata.csv');assert not any('disease' in c or 'symptom' in c for c in md.columns)
def pred(branch,prefix):
 p=pd.read_csv(RUN/branch/'query_predictions.csv');return p.rename(columns={c:prefix+c for c in p if c!='cell_key'})
d=md.merge(pred('conditional_CD8','cd8_'),on='cell_key',validate='one_to_one').merge(pred('full_TNK','tnk_'),on='cell_key',validate='one_to_one');assert len(d)==2698
d['high_confidence']=d['cd8_prediction.score.max']>=.5
d['state_primary']=np.where(d.high_confidence,d['cd8_predicted.id'],'Low confidence')
states=['C2','GZMK','Cytotoxic','ISG','Proliferating']
d['lineage_competitor_high']= (d['tnk_prediction.score.max']>=.5)&~d['tnk_predicted.id'].isin(states+['CD8_like_outside_pure_reference'])
d['full_TNK_disagrees']=d['tnk_predicted.id']!=d['cd8_predicted.id']
mk=pd.read_csv(RUN/'inputs/observed_RNA_markers.csv.gz');d=d.merge(mk,on='cell_key',validate='one_to_one')
for name,genes in {'T':['CD3D','CD3E','TRAC'],'CD8':['CD8A','CD8B'],'C2core':['TCF7','CCR7','SELL','CD44'],'Bmix':['MS4A1','CD79A'],'Myeloidmix':['LYZ','LST1'],'Stromalmix':['ACTA2','TAGLN','COL1A1'],'Endothelialmix':['PECAM1','VWF'],'NK':['GNLY','KLRD1','FCGR3A'],'gamma_delta':['TRDC','TRGC1','TRGC2'],'MAIT':['KLRB1','ZBTB16','SLC4A10']}.items():
 d[name+'_n_detected']=d[genes].gt(0).sum(axis=1)
d['nonT_two_gene_mixing_flag']=d[['Bmix_n_detected','Myeloidmix_n_detected','Stromalmix_n_detected','Endothelialmix_n_detected']].ge(2).any(axis=1)
d.to_csv(TAB/'T03_all2698_blind_predictions_and_markers.csv.gz',index=False)
pd.crosstab(d.state_primary,d['tnk_predicted.id']).to_csv(TAB/'T04_full_TNK_competition_crosstab.csv')
q=sio.mmread(gzip.open(RUN/'inputs/query_common.mtx.gz','rb')).tocsc();assert q.shape[1]==len(d)
rows=[]
for patient in sorted(d.patient.unique()):
 for mode in ['primary_score_ge0.5','all_winners']:
  for state in states:
   ix=np.where((d.patient==patient)&(d['cd8_predicted.id']==state)&(d.high_confidence if mode.startswith('primary') else True))[0]
   z=d.iloc[ix]; row=dict(patient=patient,mode=mode,state=state,n=len(z),low_confidence_n=int((~z.high_confidence).sum()),lineage_competitor_high_n=int(z.lineage_competitor_high.sum()),nonT_two_gene_mixing_n=int(z.nonT_two_gene_mixing_flag.sum()),total_UMI=int(z.RNA_UMI_original.sum()),total_common_UMI=int(z.RNA_UMI_common.sum()),detected_shared_genes=int((q[:,ix].sum(axis=1)>0).sum()) if len(ix) else 0)
   for col in ['cd8_prediction.score.max','tnk_prediction.score.max','RNA_UMI_original','RNA_nFeature_original','RNA_UMI_common','RNA_nFeature_common']:
    for quant,label in [(0,'min'),(.25,'q25'),(.5,'median'),(.75,'q75'),(1,'max')]:row[col+'_'+label]=float(z[col].quantile(quant)) if len(z) else None
   rows.append(row)
summary=pd.DataFrame(rows);summary.to_csv(TAB/'T05_patient_state_counts_scores_depth_coverage.csv',index=False)
pr=summary[summary['mode']=='primary_score_ge0.5'];n=pr.pivot(index='patient',columns='state',values='n').fillna(0).astype(int)
qual=[]
for th in [8,10]:
 for p in n.index:qual.append(dict(patient=p,minimum_cells=th,C2_n=int(n.loc[p,'C2']),GZMK_n=int(n.loc[p,'GZMK']),C2_only_eligible=bool(n.loc[p,'C2']>=th),paired_eligible=bool(n.loc[p,'C2']>=th and n.loc[p,'GZMK']>=th)))
pd.DataFrame(qual).to_csv(TAB/'T06_blind_8_10_eligibility.csv',index=False)
mkcols=[c for c in mk if c!='cell_key'];mrows=[]
for grouping in ['state_primary','patient_state']:
 keys=d.state_primary if grouping=='state_primary' else d.patient+'|'+d.state_primary
 for group,ix in keys.groupby(keys).groups.items():
  z=d.loc[ix]
  for g in mkcols:
   vals=z[g];normal=np.log1p(vals.to_numpy()/z.RNA_UMI_original.to_numpy()*10000)
   mrows.append(dict(grouping=grouping,group=group,gene=g,n=len(z),measured=bool(vals.notna().all()),detected_fraction=float(vals.gt(0).mean()),mean_raw=float(vals.mean()),mean_LogNormalize10000=float(np.nanmean(normal))))
markers=pd.DataFrame(mrows);markers.to_csv(TAB/'T07_observed_marker_identity.csv',index=False)
flags=d.groupby(['patient','state_primary']).agg(n=('cell_key','size'),lineage_competitor_high_n=('lineage_competitor_high','sum'),nonT_two_gene_mixing_n=('nonT_two_gene_mixing_flag','sum'),median_T_genes=('T_n_detected','median'),median_CD8_genes=('CD8_n_detected','median'),median_C2core_genes=('C2core_n_detected','median')).reset_index();flags.to_csv(TAB/'T08_lineage_and_mixing_evidence.csv',index=False)
validation=[]
for b in ['full_TNK','conditional_CD8']:
 v=pd.read_csv(RUN/b/'validation_predictions.csv').merge(pd.read_csv(RUN/b/'validation_truth.csv'),on='cell_key',validate='one_to_one')
 pd.crosstab(v.true_label,v['predicted.id']).to_csv(TAB/f'T09_{b}_holdout_confusion.csv')
 for mode in ['all_winners','score_ge0.5']:
  vv=v if mode=='all_winners' else v[v['prediction.score.max']>=.5]
  for st in ['C2','GZMK']:
   tp=((vv.true_label==st)&(vv['predicted.id']==st)).sum();den=(v.true_label==st).sum();pp=(vv['predicted.id']==st).sum()
   validation.append(dict(branch=b,mode=mode,state=st,truth_n=int(den),predicted_n=int(pp),TP=int(tp),recall_all_truth=float(tp/den),precision=float(tp/pp) if pp else None,total_validation=len(v),accepted=len(vv)))
pd.DataFrame(validation).to_csv(TAB/'T10_fixed_holdout_performance.csv',index=False)
footer='GSE253903 core2698; 12 anonymous patients; descriptive counts / observed RNA; Seurat5.5.1; Stage B v1'
def save(fig,name):
 fig.text(.5,.008,footer,ha='center',fontsize=7);fig.savefig(FIG/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(FIG/(name+'.svg'),bbox_inches='tight');fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(12,5));n[['C2','GZMK']].plot.bar(ax=ax[0],color=['#356d9a','#dc9a3c']);ax[0].axhline(8,color='grey',ls=':');ax[0].axhline(10,color='black',ls='--');ax[0].set_ylabel('Cells (best label score >=0.5)');ax[0].set_title('Patient coverage; same 8/10 candidates')
c2=pr[pr.state=='C2'].set_index('patient').loc[n.index];ax[1].scatter(c2.n,c2.detected_shared_genes,c=c2['RNA_UMI_original_median'],cmap='viridis');
for p,r in c2.iterrows():ax[1].annotate(p,(r.n,r.detected_shared_genes),fontsize=8)
ax[1].set(xlabel='C2 cells (score >=0.5)',ylabel='Shared genes detected in pooled C2',title='Anonymous C2 quantity and RNA coverage');fig.tight_layout(rect=[0,.04,1,1]);save(fig,'F01_patient_coverage')
pool=markers[markers.grouping=='state_primary'];gs=mkcols;ss=[s for s in states+['Low confidence'] if s in set(pool.group)]
fig,ax=plt.subplots(figsize=(16,4));xx=[];yy=[];sizes=[];colors=[]
for j,s in enumerate(ss):
 for i,g in enumerate(gs):
  r=pool[(pool.group==s)&(pool.gene==g)].iloc[0];xx.append(i);yy.append(j);sizes.append(120*r.detected_fraction);colors.append(r.mean_LogNormalize10000)
sc=ax.scatter(xx,yy,s=sizes,c=colors,cmap='viridis',vmin=0);ax.set_xticks(range(len(gs)),gs,rotation=60,ha='right');ax.set_yticks(range(len(ss)),ss);ax.set_title('Observed RNA identity: size = detection; color = mean log-normalized expression');fig.colorbar(sc,ax=ax,label='Mean log1p(count / original UMI * 10000)');fig.tight_layout(rect=[0,.06,1,1]);save(fig,'F02_observed_marker_dotplot')
cross=pd.crosstab(d.state_primary,d['tnk_predicted.id']);fig,ax=plt.subplots(figsize=(12,5));im=ax.imshow(np.log1p(cross.to_numpy()),cmap='Blues',aspect='auto');
for i in range(len(cross)):
 for j in range(len(cross.columns)):ax.text(j,i,str(cross.iloc[i,j]),ha='center',va='center',fontsize=8)
ax.set_xticks(range(len(cross.columns)),cross.columns,rotation=45,ha='right');ax.set_yticks(range(len(cross)),cross.index);ax.set(xlabel='Full T/NK best label (all scores)',ylabel='Conditional CD8 primary state',title='Lineage competitors retained; no cells silently removed');fig.colorbar(im,ax=ax,label='log1p(cell count)');fig.tight_layout(rect=[0,.05,1,1]);save(fig,'F03_full_TNK_competition')
pat=markers[(markers.grouping=='patient_state')&markers.group.str.endswith('|C2')];pg='CD3D CD3E TRAC CD8A CD8B TCF7 CCR7 SELL CD44 LEF1 IL7R GZMK GZMB PRF1 NKG7 GNLY CD4 TRDC MS4A1 LYZ ACTA2 COL1A1'.split()
fig,ax=plt.subplots(figsize=(12,6));xx=[];yy=[];sizes=[];colors=[]
patients=sorted(d.patient.unique())
for j,p in enumerate(patients):
 for i,g in enumerate(pg):
  rr=pat[(pat.group==p+'|C2')&(pat.gene==g)]
  if len(rr):
   r=rr.iloc[0];xx.append(i);yy.append(j);sizes.append(100*r.detected_fraction);colors.append(r.mean_LogNormalize10000)
sc=ax.scatter(xx,yy,s=sizes,c=colors,cmap='viridis',vmin=0);ax.set_xticks(range(len(pg)),pg,rotation=60,ha='right');ax.set_yticks(range(len(patients)),[p+f' (n={n.loc[p,"C2"]})' for p in patients]);ax.set_title('C2 observed RNA by anonymous patient; score >=0.5');fig.colorbar(sc,ax=ax,label='Mean log-normalized expression');fig.tight_layout(rect=[0,.05,1,1]);save(fig,'F04_patient_C2_marker_dotplot')
dump(RUN/'blind_analysis_done.json',dict(time=now(),pass_=True,patients=12,cells=2698,symptom_labels_loaded=False,threshold_locked=False,stage_C_started=False))
print(n.to_string());print(pd.DataFrame(validation).to_string(index=False));print('BLIND ANALYSIS COMPLETE')
