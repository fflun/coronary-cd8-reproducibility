"""Evaluate fixed-cell upstream contrasts; original RNA defines marker evidence."""
from pathlib import Path
import sys,json,hashlib,os
import numpy as np
import pandas as pd
from sklearn.metrics import adjusted_rand_score,normalized_mutual_info_score
from scipy.stats import spearmanr
from scipy.spatial import procrustes
from threadpoolctl import threadpool_limits
from common import nearest,sil,execute_jobs


def save(df,path):
    pd.DataFrame(df).to_csv(path,index=False)


def score(x,ctx,labels,nn=None):
    nn=nearest(x) if nn is None else nn
    out={'cells':len(x),'k':nn.shape[1],'new_clusters':len(set(labels)),
         'silhouette_original_labels':sil(x,ctx.new_cluster),
         'silhouette_branch_labels':sil(x,labels),
         'ARI_to_original':adjusted_rand_score(ctx.new_cluster,labels) if len(x)>1 else np.nan}
    for key,arr in [('original_cluster',ctx.new_cluster.to_numpy()),('branch_cluster',np.asarray(labels)),('dataset',ctx.dataset.to_numpy()),('sample_batch',ctx.sample_batch.to_numpy())]:
        out['same_'+key]=float((arr[nn]==arr[:,None]).mean()) if nn.shape[1] else np.nan
    return out


def main(r):
    cfg=json.loads((r/'config.json').read_text());pre=json.loads((r/'preflight.json').read_text())
    assert pre['status']=='PREFLIGHT_PASS' and json.loads((r/'upstream_complete.json').read_text())['status']=='UPSTREAM_COMPLETE'
    assert pre['code_hashes']['analysis.py']==hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    assert not (r/'analysis_started.json').exists()
    (r/'analysis_started.json').write_text(json.dumps({'status':'STARTED','script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}))
    ctx=pd.read_csv(r/'cell_context.csv',keep_default_na=False);assert len(ctx)==16323 and ctx.barcode.is_unique
    expr=pd.read_csv(r/'cell_marker_expression.csv');assert expr.barcode.equals(ctx.barcode)
    ids=pd.read_csv(r/'branch_summary.csv').branch.tolist();spaces={};labels={}
    for name in ids:
        d=pd.read_csv(r/'spaces'/f'{name}.csv');lab=pd.read_csv(r/'labels'/f'{name}.csv',keep_default_na=False)
        assert d.barcode.equals(ctx.barcode) and lab.barcode.equals(ctx.barcode)
        spaces[name]=d.iloc[:,1:].to_numpy(float);labels[name]=lab.cluster.to_numpy()
    original='H_sample30_original';global_rows=[];group_rows=[];depth=[];coherence=[];overlaps=[];cluster_stats=[];crosswalk=[]
    original_nn=nearest(spaces[original]);neighbors={}
    for name,x in spaces.items():
        print('METRICS',name,flush=True);nn=original_nn if name==original else nearest(x);neighbors[name]=nn
        global_rows.append(dict(branch=name,dimensions=x.shape[1],**score(x,ctx,labels[name],nn),NMI_to_original=normalized_mutual_info_score(ctx.new_cluster,labels[name]),source_silhouette=sil(x,ctx.dataset)))
        ov=np.array([len(set(a)&set(b))/20 for a,b in zip(nn,original_nn)])
        overlaps.append(dict(branch=name,mean_overlap_original=float(ov.mean()),median_overlap_original=float(np.median(ov))))
        for col in expr.columns[1:]:
            a=expr[col].to_numpy();sd=a.std()
            coherence.append(dict(branch=name,signal=col,kind='RNA_marker',mean_neighbor_absolute_z_difference=float(np.abs(a[nn]-a[:,None]).mean()/sd) if sd>0 else np.nan))
        for col in ['stem_related_UCell','cytotoxic_UCell','exhaustion_UCell','proliferation_UCell']:
            a=pd.to_numeric(ctx[col],errors='coerce').to_numpy();sd=np.nanstd(a)
            coherence.append(dict(branch=name,signal=col,kind='inherited_score_not_independent_truth',mean_neighbor_absolute_z_difference=float(np.nanmean(np.abs(a[nn]-a[:,None]))/sd) if sd>0 else np.nan))
        for col in ['nCount_RNA','nFeature_RNA']:
            for dim in range(x.shape[1]):depth.append(dict(branch=name,dimension=dim+1,qc=col,spearman=float(spearmanr(x[:,dim],pd.to_numeric(ctx[col])).statistic)))
        for field in ['dataset','sample_batch']:
            for group,ii in ctx.groupby(field,sort=True).indices.items():
                sub=ctx.iloc[ii].reset_index(drop=True)
                group_rows.append(dict(branch=name,group_field=field,group=group,dataset=';'.join(sorted(sub.dataset.unique())),**score(x[ii],sub,labels[name][ii])))
        for cl in sorted(set(labels[name])):
            ii=labels[name]==cl;n=int(ii.sum());src=ctx.loc[ii,'dataset'].value_counts(normalize=True);sb=ctx.loc[ii,'sample_batch'].value_counts()
            cluster_stats.append(dict(branch=name,cluster=cl,cells=n,sources=len(src),samples=len(sb),samples_ge10=int((sb>=10).sum()),max_source_fraction=float(src.max()),max_sample_fraction=float(sb.max()/n)))
        tab=pd.crosstab(ctx.new_cluster,labels[name]);tab.index.name='original_cluster';tab.columns.name='branch_cluster'
        crosswalk.extend(dict(branch=name,original_cluster=a,branch_cluster=b,cells=int(tab.loc[a,b])) for a in tab.index for b in tab.columns if tab.loc[a,b]>0)
    save(global_rows,r/'global_metrics.csv');save(group_rows,r/'within_group_metrics.csv');save(depth,r/'depth_association.csv');save(coherence,r/'marker_coherence.csv');save(overlaps,r/'neighbor_overlap.csv');save(cluster_stats,r/'cluster_support.csv');save(crosswalk,r/'cluster_crosswalk.csv')
    # Matched-unit effects: combine normalization/feature differences only where declared.
    contrasts=[('H_sample30_common50','H_sample40_common50','PC30_to40'),('H_sample30_common50','H_sample50_common50','PC30_to50'),('H_sample30_original','H_sample30_common50','PCA_refit_control'),('H_sample30_common50','H_source30','batch_unit_control'),('H_source30','LogNormalize_RPCA30','LN_method_workflow'),('LogNormalize_RPCA30','SCT_RPCA30','normalization_feature_workflow'),('SCT_RPCA30','SCT_RPCA40','SCT_output30_to40'),('SCT_RPCA30','SCT_RPCA50','SCT_output30_to50')]
    rows=[]
    for a,b,title in contrasts:
        overlap=np.array([len(set(aa)&set(bb))/20 for aa,bb in zip(neighbors[a],neighbors[b])])
        rows.append(dict(contrast=title,branch_a=a,branch_b=b,ARI=adjusted_rand_score(labels[a],labels[b]),neighbor_overlap=float(overlap.mean())))
    save(rows,r/'matched_contrasts.csv')
    pca_old=pd.read_csv(r/'spaces/PCA30_original.csv').iloc[:,1:].to_numpy();pca_new=pd.read_csv(r/'spaces/LN_PCA50.csv').iloc[:,1:31].to_numpy()
    disparity=procrustes(pca_old,pca_new)[2]
    (r/'PCA_refit_comparison.json').write_text(json.dumps({'procrustes_disparity_first30':float(disparity)}))
    # Marker profiles are compared across sample batches rather than treating cells as replicates.
    effects=pd.read_csv(r/'marker_sample_effects.csv');sample_agreement=[]
    for (branch,cl),d in effects.groupby(['branch','cluster']):
        pivot=d.pivot(index='gene',columns='sample_batch',values='delta')
        if pivot.shape[1]<3:continue
        for sample in pivot.columns:
            a=pivot[sample].to_numpy();b=pivot.drop(columns=sample).median(axis=1).to_numpy();valid=np.isfinite(a)&np.isfinite(b)
            corr=float(spearmanr(a[valid],b[valid]).statistic) if valid.sum()>=5 and np.std(a[valid])>0 and np.std(b[valid])>0 else np.nan
            sample_agreement.append(dict(branch=branch,cluster=cl,sample_batch=sample,genes=int(valid.sum()),leave_one_batch_out_profile_spearman=corr))
    save(sample_agreement,r/'marker_sample_profile_agreement.csv')
    # Re-embed the nine fixed analysis spaces; identical UMAP settings and fixed seed.
    (r/'embeddings').mkdir(exist_ok=False);umeta=[];umetrics=[]
    jobs=[(name,x,cfg['umap_common'],cfg['umap_n_neighbors'],cfg['umap_min_dist'],cfg['seed']) for name,x in spaces.items()]
    for name,z,receipt in execute_jobs(jobs,2):
        save(dict(barcode=ctx.barcode,UMAP1=z[:,0],UMAP2=z[:,1]),r/'embeddings'/f'{name}.csv');umeta.append(dict(branch=name,**receipt))
        nn=nearest(z);high=nearest(spaces[name],metric='cosine');ov=np.array([len(set(a)&set(b))/20 for a,b in zip(nn,high)])
        umetrics.append(dict(branch=name,**score(z,ctx,labels[name],nn),cosine_highdim_neighbor_retention=float(ov.mean())))
        print('UMAP_COMPLETE',name,flush=True)
    save(umetrics,r/'umap_metrics.csv');(r/'umap_receipts.json').write_text(json.dumps(umeta,indent=2))
    old_umap=pd.read_csv(Path(cfg['parent'])/'new_umap_coordinates.csv').iloc[:,1:].to_numpy();new_umap=pd.read_csv(r/'embeddings'/f'{original}.csv').iloc[:,1:].to_numpy()
    disparity=float(procrustes(old_umap,new_umap)[2]);assert disparity<1e-10,'Baseline UMAP does not reproduce'
    for x in json.loads((r/'parent_manifest.json').read_text()):assert hashlib.sha256((Path(cfg['parent'])/x['name']).read_bytes()).hexdigest()==x['sha256']
    (r/'diagnostic_complete.json').write_text(json.dumps(dict(status='DIAGNOSTIC_COMPLETE',cells=len(ctx),branches=len(ids),baseline_umap_procrustes=disparity,parent_exports_unchanged=True,within_group_rows=len(group_rows)),indent=2))


if __name__=='__main__':
    with threadpool_limits(limits=4):main(Path(sys.argv[1]))
