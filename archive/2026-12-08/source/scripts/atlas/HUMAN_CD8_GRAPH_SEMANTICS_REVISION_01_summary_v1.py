"""M3: exact fixed-key regrouping, no scores/matching/DE or original object reads."""
import os,json,math,csv,hashlib,sys
from pathlib import Path
from collections import Counter
from datetime import datetime,timezone
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_transport_v1 import ROOT,RUN,sha,save,log
def read(path,**kw):
    p=ROOT/path;log('M3_INPUT',path=str(path),sha256=sha(p));return pd.read_csv(p,**kw)
def write(df,name):
    p=RUN/name
    if p.exists():
        assert p.read_text(encoding='utf-8-sig')==df.to_csv(index=False,na_rep='NA').replace('\r\n','\n'),name+' existing result changed'
        return
    df.to_csv(p,index=False,na_rep='NA',encoding='utf-8-sig')
def save_same(p,obj):
    if p.exists():assert json.loads(p.read_text(encoding='utf-8'))==obj
    else:save(p,obj)
def comb2(x):return np.asarray(x,dtype=float)*(np.asarray(x,dtype=float)-1)/2
def main():
    log('M3_START',pid=os.getpid(),workers=1,threads=1,reason='Small sidecars; sequential reduces memory and has no material parallel gain',versions=dict(pandas=pd.__version__,numpy=np.__version__,matplotlib=matplotlib.__version__))
    c=read(Path('results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01/remote/recovery01/cell_correspondence.csv'),dtype={'old_cluster':str,'baseline_cluster':str,'shadow_cluster':str})
    assert len(c)==16323 and c.barcode.is_unique and not c.barcode.isna().any()
    cx=read(Path('results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/cell_key_crosswalk.csv'),dtype={'cluster':str})
    c=c.merge(cx[['cell_key','sample_key','candidate127','supporting473','reference_TPEX','donor_evidence']],left_on='barcode',right_on='cell_key',validate='one_to_one').drop(columns='cell_key')
    six=read(Path('results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01/cell_evidence.csv'));c['focus6']=c.barcode.isin(six.barcode)
    assert [int(c[k].sum()) for k in ['candidate127','supporting473','reference_TPEX','focus6']]==[127,473,18,6]
    assert not (c.candidate127&c.supporting473).any() and not(c.reference_TPEX&(c.candidate127|c.supporting473)).any()
    old=sorted(c.old_cluster.unique(),key=int);new=sorted(c.shadow_cluster.unique(),key=int)
    tab=pd.crosstab(c.old_cluster,c.shadow_cluster).reindex(index=old,columns=new,fill_value=0);a=tab.to_numpy();nr=a.sum(1);nc=a.sum(0);n=a.sum()
    assert n==16323 and len(old)==11 and len(new)==15
    # Exact maximum-weight injective assignment by subset DP (only 11x15 here); descriptive alignment.
    dp={0:(0,())}
    for row in a:
        nxt={}
        for mask,(v,path) in dp.items():
            for j,x in enumerate(row):
                if mask>>j&1:continue
                key=mask|(1<<j);candidate=(v+int(x),path+(j,))
                if key not in nxt or candidate[0]>nxt[key][0]:nxt[key]=candidate
        dp=nxt
    aligned_n,path=max(dp.values(),key=lambda z:z[0]);align={new[j]:old[i] for i,j in enumerate(path)}
    c['shadow_display_alignment']=c.shadow_cluster.map(align).fillna('unassigned_new_cluster')
    cross=[];local=[]
    for i,o in enumerate(old):
        for j,s in enumerate(new):cross.append(dict(old_cluster=o,shadow_cluster=s,n=int(a[i,j]),old_n=int(nr[i]),shadow_n=int(nc[j]),old_fraction=a[i,j]/nr[i],shadow_fraction=a[i,j]/nc[j],jaccard=a[i,j]/(nr[i]+nc[j]-a[i,j]),optimal_display_match=path[i]==j))
        j=int(a[i].argmax());local.append(dict(grain='old_cluster',cluster=o,n=int(nr[i]),partners=int((a[i]>0).sum()),largest_partner=new[j],intersection=int(a[i,j]),retention=a[i,j]/nr[i],purity=a[i,j]/nc[j],jaccard=a[i,j]/(nr[i]+nc[j]-a[i,j]),rare_old=nr[i]<300))
    for j,s in enumerate(new):
        i=int(a[:,j].argmax());local.append(dict(grain='shadow_cluster',cluster=s,n=int(nc[j]),partners=int((a[:,j]>0).sum()),largest_partner=old[i],intersection=int(a[i,j]),retention=a[i,j]/nc[j],purity=a[i,j]/nr[i],jaccard=a[i,j]/(nr[i]+nc[j]-a[i,j]),rare_old=False))
    cross=pd.DataFrame(cross);local=pd.DataFrame(local)
    s1=comb2(a).sum();s2=comb2(nr).sum();s3=comb2(nc).sum();ex=s2*s3/comb2(n);ari=(s1-ex)/((s2+s3)/2-ex)
    p=a/n;pr=nr/n;pc=nc/n;mi=sum(p[i,j]*math.log(p[i,j]/(pr[i]*pc[j])) for i,j in zip(*np.nonzero(a)));vi=-sum(pr*np.log(pr))-sum(pc*np.log(pc))-2*mi
    metrics=dict(n=int(n),old_groups=11,shadow_groups=15,ARI=float(ari),VI_nats=float(vi),optimal_one_to_one_aligned_n=int(aligned_n),display_alignment=align,not_a_PASS_threshold=True)
    write(c,'cell_correspondence.csv');write(cross,'cluster_crosswalk.csv');write(local,'cluster_local_changes.csv');save_same(RUN/'partition_metrics.json',metrics)
    compositions=[]
    for cluster_col in ['old_cluster','shadow_cluster']:
        for source_col in ['dataset','sample_batch','sample_key']:
            z=c.groupby([cluster_col,source_col],dropna=False).size().reset_index(name='n').rename(columns={cluster_col:'cluster',source_col:'source'})
            z['partition']=cluster_col;z['source_field']=source_col;z['cluster_N']=z.groupby('cluster').n.transform('sum');z['fraction']=z.n/z.cluster_N;compositions.append(z)
    write(pd.concat(compositions,ignore_index=True),'source_composition.csv')
    tracked=[]
    for name in ['candidate127','supporting473','reference_TPEX','focus6']:
        for r in c[c[name]].itertuples():
            i=old.index(r.old_cluster);j=new.index(r.shadow_cluster)
            tracked.append(dict(frozen_set=name,barcode=r.barcode,old_cluster=r.old_cluster,shadow_cluster=r.shadow_cluster,dataset=r.dataset,sample_batch=r.sample_batch,sample_key=r.sample_key,n_old_cluster=int(nr[i]),n_old_cluster_in_this_shadow=int(a[i,j]),other_old_peers_retained=int(a[i,j])-1,other_old_peers_total=int(nr[i])-1,peer_retention=(a[i,j]-1)/(nr[i]-1),membership_changed=False))
    write(pd.DataFrame(tracked),'frozen_sets_tracking.csv')
    # Current frozen B1-TR1 pairs, and actual BIOLOGY-staged v1 pairs are never conflated.
    matchrows=[];matches={}
    for version,pathm in [('B1_TR1_CURRENT','results/tables/atlas_CD8_B1_match_tr1_candidate_reference_membership.csv'),('BIOLOGY_ACTUAL_V1','results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/results/tables/atlas_CD8_B1_function01_candidate_reference_membership.csv')]:
        mem=read(Path(pathm),dtype={'cluster':str})
        role,ratio=('TR1_revised_primary_reference','TR1_primary_1to5') if version=='B1_TR1_CURRENT' else ('primary_reference','primary_1to5')
        r=mem[(mem.population_role==role)&(mem.reference_ratio==ratio)].copy()
        assert len(r)==630 and r.barcode.nunique()==630 and r.pairing_candidate_barcode.nunique()==126
        assert (r.groupby('pairing_candidate_barcode').size()==5).all()
        m=c.set_index('barcode');r['candidate_shadow']=r.pairing_candidate_barcode.map(m.shadow_cluster);r['reference_shadow']=r.barcode.map(m.shadow_cluster)
        assert not r[['candidate_shadow','reference_shadow']].isna().any().any()
        r['same_shadow']=r.candidate_shadow==r.reference_shadow;r['version']=version
        if 'stratum_id' not in r:r['stratum_id']=r.dataset+'||'+r.unit_id+'||'+r.cluster
        assert r.stratum_id.nunique()==60
        assert (r.cluster==r.pairing_candidate_barcode.map(m.old_cluster)).all()
        assert (r.dataset==r.pairing_candidate_barcode.map(m.dataset)).all()
        for x in r.itertuples():matchrows.append(dict(row_type='pair',version=version,dataset=x.dataset,unit_id=x.unit_id,old_cluster=x.cluster,stratum_id=x.stratum_id,reference_barcode=x.barcode,candidate_barcode=x.pairing_candidate_barcode,candidate_shadow=x.candidate_shadow,reference_shadow=x.reference_shadow,n_pairs=1,n_same_shadow=int(x.same_shadow),fraction_same_shadow=int(x.same_shadow)))
        for fields,grain in [(['stratum_id','dataset','unit_id','cluster'],'stratum'),(['dataset','unit_id'],'unit')]:
            for keys,z in r.groupby(fields,dropna=False):
                d=dict(zip(fields,keys if isinstance(keys,tuple) else (keys,)));matchrows.append(dict(row_type=grain,version=version,dataset=d['dataset'],unit_id=d['unit_id'],old_cluster=d.get('cluster','ALL'),stratum_id=d.get('stratum_id','ALL'),n_pairs=len(z),n_same_shadow=int(z.same_shadow.sum()),fraction_same_shadow=z.same_shadow.mean()))
        matches[version]=dict(pairs=630,same_shadow=int(r.same_shadow.sum()),separated=int((~r.same_shadow).sum()),strata=60,strata_with_separation=int(r.groupby('stratum_id').same_shadow.all().eq(False).sum()),pair_keys=set(zip(r.pairing_candidate_barcode,r.barcode)))
    keys1=matches['B1_TR1_CURRENT'].pop('pair_keys');keys2=matches['BIOLOGY_ACTUAL_V1'].pop('pair_keys');matches['version_overlap']=dict(exact_pairs_shared=len(keys1&keys2),TR1_only=len(keys1-keys2),BIOLOGY_v1_only=len(keys2-keys1))
    write(pd.DataFrame(matchrows),'frozen_match_dependency_impact.csv');save(RUN/'matching_version_comparison.json',matches)
    # Frozen scores; aggregation is not score recomputation.
    s=read(Path('results/tables/atlas_CD8_state01_cell_program_scores.csv'));assert len(s)==16323 and s.barcode.is_unique
    s=s.merge(c[['barcode','old_cluster','shadow_cluster']],on='barcode',validate='one_to_one');s['source_shadow']=s.dataset+'||'+s.shadow_cluster
    fields=[x for x in s if x.startswith('score_')]+['nFeature_RNA','nCount_RNA'];summary=[]
    for grain in ['old_cluster','shadow_cluster','source_shadow']:
        for gr,z in s.groupby(grain):
            for f in fields:
                v=pd.to_numeric(z[f],errors='coerce');summary.append(dict(evidence='existing_program_or_QC',grain=grain,group=gr,field=f,layer='original_value',n=len(v),n_evaluable=v.notna().sum(),n_NA=v.isna().sum(),median=v.median(),q25=v.quantile(.25),q75=v.quantile(.75),mean=v.mean(),n_detected=np.nan))
    rawpath=Path('results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz')
    raw=read(rawpath);assert len(raw)==16323*93
    assert raw[['barcode','gene']].drop_duplicates().shape[0]==len(raw)
    raw=raw.merge(c[['barcode','old_cluster','shadow_cluster','dataset']],on='barcode',validate='many_to_one');raw['source_shadow']=raw.dataset+'||'+raw.shadow_cluster
    for grain in ['old_cluster','shadow_cluster','source_shadow']:
        for layer in ['counts','data']:
            for (gr,gene),z in raw.groupby([grain,'gene'],sort=False):
                v=pd.to_numeric(z[layer],errors='coerce');summary.append(dict(evidence='existing_canonical_marker',grain=grain,group=gr,field=gene,layer=layer,n=len(v),n_evaluable=v.notna().sum(),n_NA=v.isna().sum(),median=v.median() if v.notna().any() else np.nan,q25=v.quantile(.25) if v.notna().any() else np.nan,q75=v.quantile(.75) if v.notna().any() else np.nan,mean=v.mean() if v.notna().any() else np.nan,n_detected=(v>0).sum() if v.notna().any() else np.nan))
    write(pd.DataFrame(summary),'existing_evidence_shadow_summary.csv')
    # Requested static scientific figures, no new embedding.
    figdir=RUN/'figures';figdir.mkdir(exist_ok=False)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(1,2,figsize=(16,7),layout='constrained')
    for axis,data,title in zip(ax,[a/nr[:,None],a/nc[None,:]],['Fraction of each OLD cluster','Fraction of each SHADOW cluster']):
        im=axis.imshow(data,cmap='Blues',vmin=0,vmax=1,aspect='auto');axis.set_xticks(range(len(new)),new);axis.set_yticks(range(len(old)),old);axis.set(xlabel='SNN shadow cluster',ylabel='Original NN cluster',title=title)
        for i,j in zip(*np.nonzero(a)):axis.text(j,i,str(a[i,j]),ha='center',va='center',fontsize=7,color='white' if data[i,j]>.55 else '#202020')
    fig.colorbar(im,ax=ax,shrink=.6,label='fraction');fig.suptitle('Fixed 16,323 Human CD8 | same neighbors, k20, resolution 0.6 | counts in cells');fig.savefig(figdir/'01_partition_crosswalk.png',dpi=170);plt.close(fig)
    z=local[local.grain=='old_cluster'];fig,ax=plt.subplots(figsize=(10,6),layout='constrained');ax.bar(z.cluster,z.retention,color='#426F96');ax.set_ylim(0,1.13);ax.set(xlabel='Original NN cluster (all 11)',ylabel='Largest shadow overlap / original cluster N',title='Local retention; not an identity or PASS threshold')
    for i,r in enumerate(z.itertuples()):ax.text(i,r.retention+.018,f'{r.intersection}/{r.n}\nS{r.largest_partner}',ha='center',fontsize=8)
    fig.text(.01,.005,'Human frozen atlas; split/merge counts in cluster_local_changes.csv; original n<300: C8/C9/C10',fontsize=8);fig.savefig(figdir/'02_local_retention.png',dpi=170);plt.close(fig)
    q=c[c.reference_TPEX].groupby(['old_cluster','shadow_cluster']).size().reset_index(name='n');fig,ax=plt.subplots(figsize=(11,5),layout='constrained');labels=['C'+r.old_cluster+' → S'+r.shadow_cluster for r in q.itertuples()];ax.bar(labels,q.n,color='#A57939');ax.set(ylabel='Fixed reference-label cells',title='18 fixed reference CD8.TPEX labels: redistribution, not gain/loss');ax.tick_params(axis='x',rotation=30);ax.set_ylim(0,max(q.n)+1);fig.text(.01,.005,'Membership unchanged; exploratory labels, not confirmed Tpex. Source/sample and six-cell detail in frozen_sets_tracking.csv.',fontsize=8);fig.savefig(figdir/'03_reference18_local.png',dpi=170);plt.close(fig)
    log('M3_NUMERIC_COMPLETE',metrics=metrics,matches=matches,summary_rows=len(summary),frozen_set_rows=len(tracked),UMAP='PENDING_COORDINATE_AVAILABILITY',new_scores=0,new_matching=0)
    print(json.dumps(dict(metrics=metrics,matches=matches),ensure_ascii=False))
if __name__=='__main__':main()
