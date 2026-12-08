from pathlib import Path
import json,hashlib,shutil
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[1];B=R/'results/HUMAN_CD8_GSE196943_VALIDATION_01_v1';D=B/'R3'
def table(x,n):x.to_csv(D/'tables'/n,index=False,encoding='utf-8-sig')
stats=[]
for scope in ['context','cd8']:
 old=pd.read_csv(B/'R2/remote'/scope/'cell_metadata.csv.gz').set_index('cell_key');new=pd.read_csv(D/'remote'/scope/'cell_metadata.csv.gz').set_index('cell_key');assert old.index.equals(new.index)
 for field in ['nCount_RNA','nFeature_RNA','patient','original_column_1based']:assert np.array_equal(old[field],new[field])
 oc=pd.read_csv(B/'R2/remote'/scope/'marker_counts.csv.gz').set_index('cell_key');nc=pd.read_csv(D/'remote'/scope/'marker_counts.csv.gz').set_index('cell_key');assert oc.equals(nc)
 on=pd.read_csv(B/'R2/remote'/scope/'marker_logdata.csv.gz').set_index('cell_key');nn=pd.read_csv(D/'remote'/scope/'marker_logdata.csv.gz').set_index('cell_key');err=float(np.max(np.abs(on.to_numpy()-nn.to_numpy())));assert err<1e-12
 cross=pd.crosstab(old.cluster,new.cluster);cross.index.name='R2_cluster';cross.columns.name='R3_cluster';cross.to_csv(D/'tables'/(scope+'_cluster_transition.csv'))
 hv0=set(pd.read_csv(B/'R2/remote'/scope/'HVG.csv').gene);hv1=set(pd.read_csv(D/'remote'/scope/'HVG.csv').gene)
 stats.append(dict(scope=scope,cells=len(new),clusters_R2=old.cluster.nunique(),clusters_R3=new.cluster.nunique(),HVG_R2=len(hv0),HVG_R3=len(hv1),HVG_common=len(hv0&hv1),marker_counts_unchanged=True,normalization_max_abs_difference=err,full_UMI_unchanged=True,nFeature_unchanged=True))
 p=pd.crosstab(new.cluster,new.patient).sort_index();table(p.reset_index(),scope+'_patient_composition.csv')
 fig,axs=plt.subplots(1,2,figsize=(12,4.8));colors={x:plt.get_cmap('tab10')(i) for i,x in enumerate(sorted(new.patient.unique()))}
 for ax,md,lab in zip(axs,[old,new],['R2 original features','R3 five-pair correction']):
  for patient,g in md.groupby('patient'):ax.scatter(g.UMAP1,g.UMAP2,s=1,c=[colors[patient]],label=patient,alpha=.55,rasterized=True)
  ax.set_title(lab);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2')
 axs[-1].legend(loc='center left',bbox_to_anchor=(1,0.5),markerscale=5,frameon=False)
 fig.suptitle('GSE196943 '+scope+': fixed parameters, independent UMAP coordinates')
 fig.text(.02,.015,'One point = one published exact member; colors = patients. Seurat 5.5.1 / PCA30 / SNN k20 / res0.4.\nDescriptive comparison only; layout mixing is not an acceptance criterion.',fontsize=8)
 fig.tight_layout(rect=[0,.08,1,.96]);fig.savefig(D/'figures'/(scope+'_before_after.png'),dpi=180);fig.savefig(D/'figures'/(scope+'_before_after.pdf'));plt.close(fig)
 for name in ['marker_dotplot','UMAP_cluster','UMAP_patient']:
  for ext in ['png','pdf']:shutil.copy2(D/'remote'/scope/(name+'.'+ext),D/'figures'/(scope+'_'+name+'.'+ext))
table(pd.DataFrame(stats),'R2_R3_comparison.csv')
a=pd.read_csv(D/'inputs/full_feature_ledger.csv',keep_default_na=False);a['action']=a.action.replace({'APPROVED_PAIR_SOURCE_PENDING_COUNTS_CHECK':'MERGED_OLD_SYMBOL_INTO_SAME_HGNC','APPROVED_PAIR_TARGET_PENDING_COUNTS_CHECK':'SAME_HGNC_SUM_TARGET'});table(a,'final_full_feature_ledger.csv')
con=pd.read_csv(D/'remote/merge_v3/cell_conservation.csv');assert (con.full_UMI_before==con.full_UMI_after).all() and (con.nFeature_before==con.nFeature_after).all()
table(con,'cell_conservation.csv');shutil.copy2(D/'remote/merge_v3/accepted_pairs.csv',D/'tables/accepted_pairs.csv')
(D/'receipts/COMPARISON_QA.json').write_text(json.dumps(dict(status='PASS',checks=stats,all_21991_UMI_and_nFeature_equal=True),indent=2))
print(json.dumps(stats,indent=2))
