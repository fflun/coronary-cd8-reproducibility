"""Review frozen labels/markers only. No fitted embedding, cluster or annotation changes."""
from pathlib import Path
import json,hashlib,itertools
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_HARMONY_MARKER_STABILITY_v1/run01'
D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote';T=ROOT/'results/tables/LUO_HARMONY_MARKER_STABILITY_v1'
cfg=json.loads((RUN/'config.json').read_text(encoding='utf-8'))
assert json.loads((RUN/'local_preflight.json').read_text())['status']=='LOCAL_PREFLIGHT_PASS'
T.mkdir(exist_ok=False)
for x in json.loads((RUN/'parent_manifest.json').read_text()):assert hashlib.sha256((D/x['name']).read_bytes()).hexdigest()==x['sha256']
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False);assert len(ctx)==16323 and ctx.barcode.is_unique
ids=cfg['branches'];labs={}
for b,k in ids.items():
 d=pd.read_csv(D/'labels'/f'{k}.csv');assert d.barcode.equals(ctx.barcode);labs[b]=d.cluster.str.replace('LUO_V1_','',regex=False).to_numpy()
expr=pd.read_csv(D/'cell_marker_expression.csv');assert expr.barcode.equals(ctx.barcode)
gene_cols={g:g if g in expr else g.replace('-','.') for g in cfg['marker_panel']}
assert len(set(gene_cols.values()))==45 and all(c in expr for c in gene_cols.values())
expr=expr.rename(columns={v:k for k,v in gene_cols.items()});(T/'gene_column_adaptation.json').write_text(json.dumps(gene_cols,indent=2))
def save(rows,name):pd.DataFrame(rows).to_csv(T/name,index=False)
def cls(b):return sorted(set(labs[b]),key=lambda x:int(x[1:]))
cross=[];best={}
for a,b in itertools.combinations(ids,2):
 tab=pd.crosstab(labs[a],labs[b])
 for ca in cls(a):
  best[(a,b,ca)]=tab.loc[ca].idxmax()
  for cb in cls(b):
   n=int(tab.loc[ca,cb]);na=int((labs[a]==ca).sum());nb=int((labs[b]==cb).sum())
   cross.append(dict(version_a=a,version_b=b,cluster_a=ca,cluster_b=cb,intersection=n,cells_a=na,cells_b=nb,recall=n/na,precision=n/nb,jaccard=n/(na+nb-n)))
save(cross,'all_crosswalks.csv');cw=pd.DataFrame(cross)
markers=pd.read_csv(D/'all_gene_cluster_sample_effects.csv.gz');markers=markers[markers.branch.isin(ids.values())].copy();markers['version']=markers.branch.map({v:k for k,v in ids.items()});markers['cluster']=markers.cluster.str.replace('LUO_V1_','',regex=False)
effects=pd.read_csv(D/'marker_sample_effects.csv');effects=effects[effects.branch.isin(ids.values())].copy();effects['version']=effects.branch.map({v:k for k,v in ids.items()});effects['cluster']=effects.cluster.str.replace('LUO_V1_','',regex=False)
profiles=pd.read_csv(D/'marker_sample_profile_agreement.csv');profiles=profiles[profiles.branch.isin(ids.values())].copy();profiles['version']=profiles.branch.map({v:k for k,v in ids.items()});profiles['cluster']=profiles.cluster.str.replace('LUO_V1_','',regex=False)
marker_summary=pd.read_csv(D/'marker_cluster_summary.csv');marker_summary=marker_summary[marker_summary.branch.isin(ids.values())].copy();marker_summary['version']=marker_summary.branch.map({v:k for k,v in ids.items()});marker_summary['cluster']=marker_summary.cluster.str.replace('LUO_V1_','',regex=False)
stable=[];stablegenes=[];retention=[];support=[]
for b in ids:
 for cl in cls(b):
  ix=labs[b]==cl;d=ctx[ix];sc=d.dataset.value_counts();sb=d.sample_batch.value_counts();ms=marker_summary[(marker_summary.version==b)&(marker_summary.cluster==cl)].iloc[0]
  ps=profiles[(profiles.version==b)&(profiles.cluster==cl)].leave_one_batch_out_profile_spearman
  pos=markers[(markers.version==b)&(markers.cluster==cl)&markers.positive_consistent&markers.is_panel]
  support.append(dict(version=b,cluster=cl,cells=int(ix.sum()),sources=len(sc),samples=len(sb),samples_ge10=int((sb>=10).sum()),dominant_source=sc.index[0],dominant_source_fraction=sc.iloc[0]/ix.sum(),dominant_batch=sb.index[0],dominant_batch_fraction=sb.iloc[0]/ix.sum(),matched_batches=int(ms.matched_batches),matched_sources=int(ms.sources),median_marker_profile_correlation=ps.median(),positive_panel=';'.join(pos.sort_values('median_log2CPM_difference',ascending=False).gene),positive_nonribomito=int(ms.positive_nonribomito) if pd.notna(ms.positive_nonribomito) else 0))
for cl in cls('H30'):
 c40=best[('H30','H40',cl)];c50=best[('H30','H50',cl)];mapped={'H30':cl,'H40':c40,'H50':c50};rows=[]
 sets={b:set(ctx.barcode[labs[b]==c]) for b,c in mapped.items()};core=set.intersection(*sets.values())
 stats={}
 for b,c in [('H40',c40),('H50',c50)]:
  x=cw[(cw.version_a=='H30')&(cw.version_b==b)&(cw.cluster_a==cl)&(cw.cluster_b==c)].iloc[0];stats[b+'_recall']=x.recall;stats[b+'_precision']=x.precision;stats[b+'_jaccard']=x.jaccard
  for sample,ii in ctx.groupby('sample_batch').indices.items():
   na=int((labs['H30'][ii]==cl).sum());nb=int((labs[b][ii]==c).sum());n=int(((labs['H30'][ii]==cl)&(labs[b][ii]==c)).sum())
   retention.append(dict(original_cluster=cl,version=b,mapped_cluster=c,sample_batch=sample,dataset=ctx.iloc[ii[0]].dataset,n_original=na,n_new=nb,intersection=n,recall=n/na if na else np.nan,precision=n/nb if nb else np.nan,evaluable=na>=10 and nb>=10))
 for b,c in mapped.items():
  z=markers[(markers.version==b)&(markers.cluster==c)].set_index('gene');rows.append(z)
 common=set.intersection(*(set(z.index[z.positive_consistent]) for z in rows));nontech={g for g in common if not g.startswith(('MT-','RPL','RPS'))};panel=nontech&set(cfg['marker_panel'])
 for gene in nontech:
  stablegenes.append(dict(original_cluster=cl,H40_cluster=c40,H50_cluster=c50,gene=gene,min_median_log2CPM=min(z.loc[gene,'median_log2CPM_difference'] for z in rows),min_matched_batches=min(z.loc[gene,'matched_batches'] for z in rows),min_positive_fraction=min(z.loc[gene,'positive_fraction'] for z in rows),panel=gene in panel))
 stable.append(dict(H30_cluster=cl,H40_cluster=c40,H50_cluster=c50,cells30=len(sets['H30']),cells40=len(sets['H40']),cells50=len(sets['H50']),core_cells=len(core),core_fraction_original=len(core)/len(sets['H30']),mutual70_all=all(stats[b+'_'+m]>=.7 for b in ['H40','H50'] for m in ['recall','precision']),stable_nonribomito_genes=len(nontech),stable_panel=';'.join(sorted(panel)),**stats))
save(stable,'baseline_cluster_stability.csv');sg=pd.DataFrame(stablegenes).sort_values(['original_cluster','min_median_log2CPM'],ascending=[True,False]);sg.to_csv(T/'stable_positive_genes.csv',index=False);save(retention,'retention_by_batch.csv');save(support,'cluster_support_review.csv')

# Focus is a preselected computational group; expression is never used to redefine membership.
focus={b:labs[b]==cfg['focus'][b] for b in ids};core=np.logical_and.reduce(list(focus.values()));union=np.logical_or.reduce(list(focus.values()))
membership=pd.DataFrame(dict(barcode=ctx.barcode,H30_focus=focus['H30'],H40_focus=focus['H40'],H50_focus=focus['H50'],all_three_core=core,any_focus=union,dataset=ctx.dataset,sample_batch=ctx.sample_batch))
membership.to_csv(T/'focus_membership_comparison.csv',index=False)
sample_rows=[];focus_rows=[];group_rows=[];core_rows=[];triogenes=['TCF7','LEF1','CCR7'];five=triogenes+['SELL','IL7R']
for b in ids:
 cl=cfg['focus'][b];e=effects[(effects.version==b)&(effects.cluster==cl)]
 fp=e.pivot(index='sample_batch',columns='gene',values='delta')
 for sample,ii in ctx.groupby('sample_batch').indices.items():
  take=ii[focus[b][ii]];n=len(take);nr=len(ii)-n;row=dict(version=b,cluster=cl,sample_batch=sample,dataset=ctx.iloc[ii[0]].dataset,total_cells=len(ii),focus_cells=n,focus_fraction=n/len(ii),matched=n>=10 and nr>=10)
  for gene in five:
   row[gene+'_mean_lognorm']=expr.iloc[take][gene].mean() if n else np.nan;row[gene+'_pct']=float((expr.iloc[take][gene]>0).mean()) if n else np.nan;row[gene+'_delta_CPM']=fp.loc[sample,gene] if sample in fp.index else np.nan
  row['all3_detected_fraction']=float((expr.iloc[take][triogenes]>0).all(axis=1).mean()) if n else np.nan
  row['trio_positive']=bool((fp.loc[sample,triogenes]>0).all()) if sample in fp.index else False
  row['trio_ge_half_log2']=bool((fp.loc[sample,triogenes]>=.5).all()) if sample in fp.index else False
  row['five_positive']=bool((fp.loc[sample,five]>0).all()) if sample in fp.index else False
  sample_rows.append(row)
 for gene in cfg['marker_panel']:
  z=markers[(markers.version==b)&(markers.cluster==cl)&(markers.gene==gene)].iloc[0]
  focus_rows.append(dict(version=b,cluster=cl,gene=gene,median_log2CPM_difference=z.median_log2CPM_difference,positive_fraction=z.positive_fraction,negative_fraction=z.negative_fraction,pct_target=z.pct_target,positive_consistent=z.positive_consistent,matched_batches=z.matched_batches,matched_sources=z.sources))
 for kind,mask in [('shared_core',core),('added_vs_H30',focus[b]&~focus['H30']),('lost_vs_H30',focus['H30']&~focus[b]),('version_focus',focus[b])]:
  for sample,ii in ctx.groupby('sample_batch').indices.items():
   take=ii[mask[ii]]
   if not len(take):continue
   for gene in cfg['marker_panel']:
    core_rows.append(dict(version=b,group=kind,sample_batch=sample,dataset=ctx.iloc[ii[0]].dataset,cells=len(take),gene=gene,mean_lognorm=expr.iloc[take][gene].mean(),detected_fraction=float((expr.iloc[take][gene]>0).mean())))
save(sample_rows,'focus_sample_support.csv');save(focus_rows,'focus_marker_summary.csv');save(core_rows,'focus_boundary_expression_by_batch.csv')
smp=pd.DataFrame(sample_rows)
for b in ids:
 for source,d in smp[smp.version==b].groupby('dataset'):
  q=d[d.matched];group_rows.append(dict(version=b,dataset=source,source_cells=int(d.total_cells.sum()),focus_cells=int(d.focus_cells.sum()),samples_with_focus=int((d.focus_cells>0).sum()),matched_batches=len(q),trio_positive_batches=int(q.trio_positive.sum()),trio_ge_half_batches=int(q.trio_ge_half_log2.sum()),five_positive_batches=int(q.five_positive.sum()),median_trio_min_effect=q[[g+'_delta_CPM' for g in triogenes]].min(axis=1).median()))
save(group_rows,'focus_source_support.csv')

# Source-stratified marker direction prevents dominance by the largest cohort being hidden.
src_rows=[]
for (b,c,source,gene),d in effects.groupby(['version','cluster','dataset','gene']):
 src_rows.append(dict(version=b,cluster=c,dataset=source,gene=gene,matched_batches=d.sample_batch.nunique(),median_delta=d.delta.median(),positive_fraction=(d.delta>0).mean(),negative_fraction=(d.delta<0).mean(),positive_descriptive_support=d.sample_batch.nunique()>=3 and d.delta.median()>=.5 and (d.delta>0).mean()>=.75))
save(src_rows,'marker_direction_by_source.csv')
meta=ctx.groupby('dataset').agg(cells=('barcode','size'),sample_batches=('sample_batch','nunique'),donor_status_values=('donor_status',lambda x:';'.join(sorted(set(x)))),conditions=('condition_analysis',lambda x:';'.join(sorted(set(x)))),tissues=('tissue_site',lambda x:';'.join(sorted(set(x)))),assays=('assay_type',lambda x:';'.join(sorted(set(x)))))
meta.to_csv(T/'input_context_summary.csv')
(RUN/'local_review_complete.json').write_text(json.dumps(dict(status='LOCAL_REVIEW_COMPLETE',cells=len(ctx),branches=3,core_focus_cells=int(core.sum()),focus_union_cells=int(union.sum()),cells_or_annotations_modified=False,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2))
print(pd.DataFrame(stable).round(3).to_string(index=False));print('\nFOCUS SOURCE SUPPORT\n'+pd.DataFrame(group_rows).round(3).to_string(index=False));print('FOCUS CORE',core.sum(),'UNION',union.sum())
