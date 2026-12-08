"""Identity-only assessment. No regional labels or coordinates are accessed."""
from preflight_and_prepare import ROOT,RUN,TAB,dump,sha
import pandas as pd
import numpy as np

core=['TCF7','CCR7','SELL','CD44']
ref=pd.read_csv(ROOT/'results/LUO_PURE_ENTRY_v1/run01/remote/LUO_CD8AB_panel_counts.csv.gz')
labels=pd.read_csv(ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz')
print('reference columns',ref.columns[:6].tolist(),labels.columns[:8].tolist(),flush=True)
ref=labels[['barcode','new_cluster','refined_6state']].merge(ref,on='barcode',validate='one_to_one')
assert len(ref)==15973 and (ref.new_cluster=='LUO_V1_C2').sum()==2153
query=pd.read_csv(RUN/'inputs/Severe_S496626_T_context_counts.csv.gz').set_index('cell_key')
cl=pd.read_csv(TAB/'T03_primary_cell_clusters.csv',dtype={'cluster':str}).set_index('cell_key')
q=query.loc[cl.index]
genes=[g for g in q if g in ref.columns]
assert set(core).issubset(genes)
nr=ref[genes].div(ref.library_size_14275,axis=0)*10000
nq=q[genes].div(q.sum(axis=1),axis=0)*10000
def contrast(x,mask):
    return np.log2((x.loc[mask].mean()+1)/(x.loc[~mask].mean()+1))
rc2=(ref.new_cluster=='LUO_V1_C2')
rfc=contrast(nr,rc2)
features=pd.DataFrame({'gene':genes,'reference_C2_vs_rest_log2FC':rfc.values,
    'ref_C2_detect':(ref.loc[rc2,genes]>0).mean().values,
    'ref_rest_detect':(ref.loc[~rc2,genes]>0).mean().values})
rows=[]
for k in sorted(cl.cluster.unique()):
    mask=cl.cluster==k
    qfc=contrast(nq,mask)
    features[f'query_cluster{k}_vs_rest_log2FC']=qfc.values
    for name,gg in [('shared_panel',genes),('exclude_four_definition_markers',[g for g in genes if g not in core])]:
        a=rfc.loc[gg];b=qfc.loc[gg]
        rows.append({'cluster':k,'gene_scope':name,'n_genes':len(gg),
            'pearson_logFC':np.corrcoef(a,b)[0,1],
            'spearman_logFC':np.corrcoef(a.rank(),b.rank())[0,1],
            'direction_agreement_nonzero':np.mean(np.sign(a[a.ne(0)&b.ne(0)])==np.sign(b[a.ne(0)&b.ne(0)])),
            'interpretation':'descriptive only; targeted panel, distinct platform, curated reference gene panel'})
features.to_csv(TAB/'T07_reference_vs_query_gene_contrasts.csv',index=False)
pd.DataFrame(rows).to_csv(TAB/'T08_reference_concordance.csv',index=False)

obs=[]
for k in sorted(cl.cluster.unique()):
    x=q.loc[cl.cluster==k]
    early=x[core].gt(0).sum(axis=1)
    cyto=x[['NKG7','GZMK','CCL5','GZMB','PRF1','GNLY']].gt(0).any(axis=1)
    terminal=x[['GZMB','PRF1','GNLY']].gt(0).any(axis=1)
    obs.append({'cluster':k,'n':len(x),'TCF7_detected':int(x.TCF7.gt(0).sum()),
      'TCF7_and_any_other_core':int((x.TCF7.gt(0)&x[core[1:]].gt(0).any(axis=1)).sum()),
      'any2_core':int(early.ge(2).sum()),'any_core':int(early.ge(1).sum()),
      'TCF7_with_any_effector':int((x.TCF7.gt(0)&cyto).sum()),
      'TCF7_without_terminal3':int((x.TCF7.gt(0)&~terminal).sum()),
      'any_effector':int(cyto.sum()),'terminal3_detected':int(terminal.sum()),
      'ACTA2_or_COL1A1':int(x[['ACTA2','COL1A1']].gt(0).any(axis=1).sum()),
      'nCount_bio_median':float(x.sum(axis=1).median()),
      'note':'descriptive coexpression, not a new cell definition or removal gate'})
pd.DataFrame(obs).to_csv(TAB/'T09_coexpression_and_depth.csv',index=False)

cross=[];st=[]
for branch in ['PC15','res03','res10','omit4','ultraclean']:
    b=pd.read_csv(TAB/f'T03_{branch}_cell_clusters.csv',dtype={'cluster':str}).set_index('cell_key')
    j=cl[['cluster']].join(b[['cluster']],how='inner',lsuffix='_primary',rsuffix='_branch')
    for (p,k),v in j.groupby(['cluster_primary','cluster_branch']):
        n1=(j.cluster_primary==p).sum();n2=(j.cluster_branch==k).sum()
        cross.append({'branch':branch,'primary_cluster':p,'branch_cluster':k,'overlap':len(v),
          'primary_n_in_shared_cells':int(n1),'branch_n_in_shared_cells':int(n2),'jaccard':len(v)/(n1+n2-len(v))})
    sm=pd.read_csv(TAB/f'T04_{branch}_marker_summary.csv',dtype={'cluster':str})
    for k in sm.cluster.unique():
        v=sm[sm.cluster==k].set_index('gene')
        st.append({'branch':branch,'cluster':k,'n':int(v.n.iloc[0]),
           **{g:float(v.loc[g,'pct_detected']) for g in ['TCF7','CCR7','SELL','CD44','IL7R','GZMB','PRF1','CCL5','ACTA2','COL1A1']}})
pd.DataFrame(cross).to_csv(TAB/'T10_cell_overlap_between_branches.csv',index=False)
pd.DataFrame(st).to_csv(TAB/'T11_sensitivity_marker_profiles.csv',index=False)
dump(RUN/'identity_evidence_ready.json',{'pass':True,'region_metadata_read':False,
    'reference_cells':15973,'reference_C2':2153,'shared_reference_panel_genes':len(genes),
    'query_cells':len(q),'reference_join_unique':True,'core_genes':core,
    'outputs':['T07','T08','T09','T10','T11']})
print(pd.DataFrame(rows).to_string(index=False))
print(pd.DataFrame(obs).to_string(index=False))
print(features[features.gene.isin(core+['IL7R','NKG7','GZMK','CCL5','GZMB','PRF1','GNLY'])].to_string(index=False))
