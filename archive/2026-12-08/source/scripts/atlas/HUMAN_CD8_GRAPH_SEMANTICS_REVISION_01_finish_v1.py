"""Delivery checks and figures only; no graph or expression computation."""
import sys,json,os,math,shutil
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_transport_v1 import ROOT,RUN,log,sha,save
def embedding():
    path=RUN/'remote/embedding/original_umap.csv';r=json.loads((RUN/'remote/embedding/embedding_receipt.json').read_text());assert sha(path)==r['sidecar_sha256']
    em=pd.read_csv(path);c=pd.read_csv(RUN/'cell_correspondence.csv',dtype={'old_cluster':str,'shadow_cluster':str});assert list(c.barcode)==list(em.barcode)
    xy=em.iloc[:,1:].to_numpy();assert xy.shape==(16323,2) and np.isfinite(xy).all()
    old=json.loads((RUN/'remote/science/components_pre.json').read_text());assert old['reduction_cd8_umap_harmony']==r['reduction_object_sha256']
    colors=['#4477AA','#EEAA33','#228833','#CC6677','#AA4499','#66AACC','#887733','#44AA99','#AA3377','#777777','#332288','#88CCEE','#DDCC77','#117733','#882255']
    alignment=json.loads((RUN/'partition_metrics.json').read_text())['display_alignment'];oldmap={str(i):colors[i] for i in range(11)}
    shadowmap={s:oldmap[o] for s,o in alignment.items()};extra=[s for s in sorted(c.shadow_cluster.unique(),key=int) if s not in shadowmap]
    shadowmap.update({s:colors[11+i] for i,s in enumerate(extra)})
    fig,axes=plt.subplots(1,2,figsize=(14,6),layout='constrained',sharex=True,sharey=True)
    for ax,col,palette,title in zip(axes,['old_cluster','shadow_cluster'],[oldmap,shadowmap],['Original NN: 11 clusters','Same-neighbor SNN shadow: 15 clusters']):
        for group in sorted(c[col].unique(),key=int):
            ix=c[col].eq(group).to_numpy();ax.scatter(xy[ix,0],xy[ix,1],s=2,c=palette[group],alpha=.55,rasterized=True)
            x,y=np.median(xy[ix],axis=0);ax.text(x,y,group,ha='center',va='center',fontsize=10,bbox=dict(facecolor='white',edgecolor='#444444',alpha=.8,pad=1))
        ax.set(title=title,xlabel='Original CD8 Harmony UMAP 1',ylabel='Original CD8 Harmony UMAP 2')
    fig.suptitle('Human frozen 16,323 cells | unchanged coordinates | k20 / res0.6 / seed20260827')
    fig.text(.01,.005,'SNN colors aligned by maximum one-to-one overlap for display only; all split/merge edges retained in tables. No new annotation.',fontsize=8)
    fig.get_layout_engine().set(rect=(0,.06,1,.94))
    p=RUN/'figures/04_original_umap_comparison.png'
    if p.exists():
        draft=RUN/'visual_QA_drafts';draft.mkdir(exist_ok=True);assert not (draft/p.name).exists();shutil.copy2(p,draft/p.name)
    fig.savefig(p,dpi=180);plt.close(fig)
    log('EMBEDDING_FIGURE_COMPLETE',source_reads_total=2,coordinate_hash_match=True,original_reduction_hash_match=True,UMAP_recomputed=False)
def presentation_repair():
    log('VISUAL_QA_REPAIR',finding='Bottom caption crowded x-axis on local-retention and UMAP PNG; reserve footer space, preserve drafts; unchanged numeric source.')
    d=RUN/'visual_QA_drafts';d.mkdir(exist_ok=True)
    z=pd.read_csv(RUN/'cluster_local_changes.csv',dtype={'cluster':str,'largest_partner':str});z=z[z.grain.eq('old_cluster')]
    fig,ax=plt.subplots(figsize=(10,6),layout='constrained');ax.bar(z.cluster,z.retention,color='#426F96');ax.set_ylim(0,1.13);ax.set(xlabel='Original NN cluster (all 11)',ylabel='Largest shadow overlap / original cluster N',title='Local retention; not an identity or PASS threshold')
    for i,r in enumerate(z.itertuples()):ax.text(i,r.retention+.018,f'{r.intersection}/{r.n}\nS{r.largest_partner}',ha='center',fontsize=8)
    fig.text(.01,.012,'Human frozen atlas; split/merge counts in cluster_local_changes.csv; original n<300: C8/C9/C10',fontsize=8)
    fig.get_layout_engine().set(rect=(0,.065,1,.935));p=RUN/'figures/02_local_retention.png';assert not(d/p.name).exists();shutil.copy2(p,d/p.name);fig.savefig(p,dpi=170);plt.close(fig)
    embedding()
    p=RUN/'existing_evidence_shadow_summary.csv';s=pd.read_csv(p);s['IQR']=s.q75-s.q25;s.to_csv(p,index=False,encoding='utf-8-sig',na_rep='NA')
def verify():
    c=pd.read_csv(RUN/'cell_correspondence.csv',dtype={'old_cluster':str,'baseline_cluster':str,'shadow_cluster':str});t=pd.read_csv(RUN/'cluster_crosswalk.csv',dtype={'old_cluster':str,'shadow_cluster':str});q=[]
    def check(name,val,detail=''):
        q.append(dict(check=name,passed=bool(val),detail=detail));assert val,name
    check('16323_unique_keys',len(c)==16323 and c.barcode.is_unique)
    base=c.groupby(['old_cluster','baseline_cluster']).size().reset_index();check('baseline_bijection',base.groupby('old_cluster').size().eq(1).all() and base.groupby('baseline_cluster').size().eq(1).all())
    check('crosswalk_full_grid',len(t)==11*15 and t.n.sum()==16323)
    observed=c.groupby(['old_cluster','shadow_cluster']).size().to_dict()
    check('crosswalk_independent_count',all(observed.get((r.old_cluster,r.shadow_cluster),0)==r.n for r in t.itertuples()))
    # Independent pair-count expression for ARI and conditional entropy for VI.
    choose=lambda x:x*(x-1)/2
    aa=c.groupby('old_cluster').size();bb=c.groupby('shadow_cluster').size();N=len(c);A=sum(choose(int(v)) for v in aa);B=sum(choose(int(v)) for v in bb);X=sum(choose(int(v)) for v in observed.values());E=A*B/choose(N);ari=(X-E)/((A+B)/2-E)
    vi=sum(v/N*(math.log(aa[o]/v)+math.log(bb[s]/v)) for (o,s),v in observed.items())
    m=json.loads((RUN/'partition_metrics.json').read_text());check('ARI_independent_formula',abs(ari-m['ARI'])<1e-12);check('VI_conditional_entropy',abs(vi-m['VI_nats'])<1e-12)
    tr=pd.read_csv(RUN/'frozen_sets_tracking.csv');check('127_473_18_6_all_retained',tr.groupby('frozen_set').barcode.nunique().to_dict()==dict(candidate127=127,supporting473=473,reference_TPEX=18,focus6=6))
    check('frozen_membership_not_changed',not tr.membership_changed.any())
    deps=pd.read_csv(RUN/'frozen_match_dependency_impact.csv');pairs=deps[deps.row_type.eq('pair')];look=c.set_index('barcode').shadow_cluster
    for ver,g in pairs.groupby('version'):
        same=[look[r.candidate_barcode]==look[r.reference_barcode] for r in g.itertuples()]
        check('exact_pair_overlay_'+ver,len(g)==630 and sum(same)==g.n_same_shadow.sum())
    for f in json.loads((RUN/'local_input_pre.json').read_text())['files']:check('frozen_input_'+f['path'],sha(ROOT/f['path'])==f['sha256'])
    e=pd.read_csv(RUN/'existing_evidence_shadow_summary.csv');check('evidence_n_NA_closure',(e.n==e.n_evaluable+e.n_NA).all());check('fixed_93_genes_only',e[e.evidence.eq('existing_canonical_marker')].field.nunique()==93)
    absent=e[e.field.isin(['CXCL13','TRAV1-2'])];check('unavailable_features_NA_not_zero',absent.n_evaluable.eq(0).all() and absent['median'].isna().all())
    for phase in ['toy','recovery01','embedding']:check('remote_exit0_'+phase,json.loads((RUN/f'remote/{phase}/exit.json').read_text())['exit_code']==0)
    post=json.loads((RUN/'remote/embedding/embedding_receipt.json').read_text());check('source_hash_final_unchanged',post['source_unchanged']);check('second_read_exception_explicit',post['original_RDS_reads_total']==2)
    pd.DataFrame(q).to_csv(RUN/'qc_checks.csv',index=False,encoding='utf-8-sig');log('DELIVERY_QC',checks=len(q),passed=all(r['passed'] for r in q));print('QC',len(q))
def source_figure():
    c=pd.read_csv(RUN/'cell_correspondence.csv',dtype={'old_cluster':str,'shadow_cluster':str});c=c[c.reference_TPEX].copy();c['transition']='C'+c.old_cluster+' to S'+c.shadow_cluster
    t=pd.crosstab(c.transition,c.dataset);colors={'GSE314596':'#4477AA','GSE198750':'#CCAA55','GSE317680':'#AA6677'}
    fig,ax=plt.subplots(figsize=(11,6),layout='constrained');bottom=np.zeros(len(t))
    for dataset in t.columns:
        ax.bar(t.index,t[dataset],bottom=bottom,label=dataset,color=colors[dataset])
        for i,v in enumerate(t[dataset]):
            if v:ax.text(i,bottom[i]+v/2,str(v),ha='center',va='center',fontsize=10)
        bottom+=t[dataset].to_numpy()
    ax.set(ylabel='Fixed reference-label cells',title='18 reference CD8.TPEX labels: source and local redistribution');ax.set_ylim(0,max(bottom)+1);ax.legend(frameon=False);ax.tick_params(axis='x',rotation=20)
    fig.text(.01,.012,'Frozen n=18 (12 / 5 / 1 by dataset). Cell counts are not biological replicates; no membership gain/loss or identity upgrade.',fontsize=8)
    fig.get_layout_engine().set(rect=(0,.06,1,.94));p=RUN/'figures/03_reference18_local.png';d=RUN/'visual_QA_drafts';assert not(d/p.name).exists();shutil.copy2(p,d/p.name);fig.savefig(p,dpi=170);plt.close(fig)
    log('SOURCE_FIGURE_COMPLETE',cells=18,sources=3,membership_unchanged=True)
if __name__=='__main__':
    if sys.argv[1]=='embedding':embedding()
    elif sys.argv[1]=='verify':verify()
    elif sys.argv[1]=='presentation':presentation_repair()
    elif sys.argv[1]=='sourcefigure':source_figure()
