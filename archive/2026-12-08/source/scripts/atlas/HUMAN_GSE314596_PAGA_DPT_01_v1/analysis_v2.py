"""Authorized frozen-PCA PAGA/DPT, staged resumable outputs; no DE or new labels."""
import os
for _v in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
    os.environ[_v]='1'
import sys,json,hashlib,time,itertools,warnings,heapq,resource
from pathlib import Path
import numpy as np,pandas as pd,scanpy as sc,anndata as ad
from scipy.sparse.csgraph import connected_components
from scipy.stats import gaussian_kde,spearmanr
from skmisc.loess import loess
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from concurrent.futures import ProcessPoolExecutor
sc.settings.n_jobs=1
plt.rcParams.update({'font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
ROOT=Path(sys.argv[1]);OUT=Path.cwd();CFG=json.loads((ROOT/'inputs/config.json').read_text())
STATES=CFG['state_ids']; ROOT_STATE=CFG['root_state']; ROOT_INDEX=STATES.index(ROOT_STATE)
COLORS=['#4477AA','#228833','#CCBB44','#EE6677','#AA3377','#66CCEE','#888888','#DDAA33','#44AA99','#882255','#999933']
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,indent=2,allow_nan=False))
def event(s,**kw):
    r=dict(time=time.time(),event=s,**kw)
    with (OUT/'execution.jsonl').open('a') as f:f.write(json.dumps(r)+'\n')
    print(json.dumps(r),flush=True)
def csv(x,p):x.to_csv(p,index=False,na_rep='NA')
def load():
    assert json.loads((ROOT/'export/receipt.json').read_text())['status']=='M0_INPUT_EXPORT_PASS'
    m=pd.read_csv(ROOT/'export/cells.csv',dtype={'cluster':str}).set_index('cell_key',drop=False)
    p=pd.read_csv(ROOT/'export/pca.csv',index_col=0).loc[m.index].to_numpy()
    u=pd.read_csv(ROOT/'export/umap.csv',index_col=0).loc[m.index].to_numpy()
    for c in ['is_A','is_B','is_AB','is_excluded']:m[c]=m[c].astype(str).str.lower().isin(['true','1'])
    assert len(m)==CFG['n_cells'] and m.index.is_unique and m.is_A.sum()==CFG['n_A'] and m.is_B.sum()==CFG['n_B']
    assert (m.is_A&m.is_B).sum()==0 and m.is_excluded.sum()==0 and set(m.cluster)==set(STATES) and m.patient_unit_id.nunique()==CFG['n_patients']
    return m,p,u
def neighbors(a,k):
    sc.pp.neighbors(a,n_neighbors=k,n_pcs=CFG['pca_dims'],use_rep='X_pca',metric='euclidean',method='umap',transformer='sklearn',random_state=CFG['seed'])
def synth():
    assert len([(i,j) for i in range(len(STATES)) for j in range(i+1,len(STATES))])==len(STATES)*(len(STATES)-1)//2
    # Additional algorithmic preflight does not read research objects.
    rng=np.random.default_rng(253903);a=ad.AnnData(rng.normal(size=(100,30)))
    a.obsm['X_pca']=a.X.copy();a.obs['cluster']=pd.Categorical(np.repeat(['0','1'],50))
    neighbors(a,15);sc.tl.paga(a,groups='cluster',model='v1.2',use_rna_velocity=False)
    b=a[np.arange(95)].copy();sc.tl.diffmap(b,n_comps=15,random_state=253903);b.uns['iroot']=3;sc.tl.dpt(b,n_dcs=10,n_branchings=0)
    assert np.isfinite(b.obs.dpt_pseudotime).all() and b.obs.dpt_pseudotime.iloc[3]==0
    fig,ax=plt.subplots();ret=sc.pl.paga_path(b,nodes=['0','1'],keys=list(b.var_names[:2]),n_avg=50,normalize_to_zero_one=False,use_raw=False,show=False,ax=ax,return_data=True)
    assert isinstance(ret,pd.DataFrame) and len(ret)>0;fig.savefig(OUT/'synthetic_native_heatmap.png');plt.close(fig)
    x=np.array([0,.05,.999,1]);mask=(x>=.95)&(x<=1);assert mask.sum()==2
    assert shortest(np.array([[0,.8,.2],[.8,0,.8],[.2,.8,0]]),0,2)==[0,1,2]
    dump(OUT/'logic_synthetic_pass.json',dict(status='PASS',real_expression_read=False,checks=['explicit_exact_neighbors','induced_graph_diffmap_dpt','window_endpoint','weighted_path']))
def shortest(w,source,target):
    heap=[(0.,(source,))];seen=set()
    while heap:
        d,path=heapq.heappop(heap);i=path[-1]
        if i in seen:continue
        seen.add(i)
        if i==target:return list(path)
        for j in range(len(w)):
            if w[i,j]>0 and j not in path:heapq.heappush(heap,(d-np.log(min(float(w[i,j]),1)),path+(j,)))
    return []
def graph(k):
    d=OUT/f'k{k}';d.mkdir(exist_ok=True)
    if (d/'graph_receipt.json').exists():return k
    m,p,u=load();a=ad.AnnData(np.zeros((len(m),1)),obs=m.copy());a.obsm['X_pca']=p;a.obsm['X_umap']=u
    a.obs['cluster']=pd.Categorical(a.obs['cluster'],categories=STATES)
    neighbors(a,k);sc.tl.paga(a,groups='cluster',model='v1.2',use_rna_velocity=False)
    a.write_h5ad(d/'global_graph.h5ad')
    w=a.uns['paga']['connectivities'].toarray();csv(pd.DataFrame(w,index=STATES,columns=STATES).reset_index(names='cluster'),d/'paga_matrix.csv')
    csv(pd.DataFrame([dict(source=STATES[i],target=STATES[j],weight=w[i,j],shown_005=bool(w[i,j]>=.05),shown_010=bool(w[i,j]>=.1)) for i in range(len(STATES)) for j in range(i+1,len(STATES))]),d/'paga_edges.csv')
    b=a[~m.is_excluded].copy();n,l=connected_components(b.obsp['connectivities'],directed=False)
    b.obs['component']=l;csv(b.obs[['cell_key','cluster','patient_unit_id','is_A','is_B','component']].reset_index(drop=True),d/'components.csv')
    receipts=[]
    for c in range(n):
        z=b[l==c].copy();status='NA_TOO_SMALL_FOR_FIXED_DIFFMAP15'
        if z.n_obs>15:
            sc.tl.diffmap(z,n_comps=15,random_state=CFG['seed']);status='DIFFMAP_READY'
            z.write_h5ad(d/f'component_{c}.h5ad')
            coords=pd.DataFrame(z.obsm['X_diffmap'],columns=[f'DC{i}' for i in range(15)],index=z.obs_names)
            csv(coords.reset_index(names='cell_key'),d/f'component_{c}_diffmap.csv')
        receipts.append(dict(component=c,n=z.n_obs,anchor=int((z.obs.cluster==ROOT_STATE).sum()),A=int(z.obs.is_A.sum()),B=int(z.obs.is_B.sum()),status=status))
    csv(pd.DataFrame(receipts),d/'component_summary.csv')
    paths=[]
    for end in [i for i,v in enumerate(STATES) if v!=ROOT_STATE]:
        nodes=shortest(w,ROOT_INDEX,end)
        paths.append(dict(path_id=f'C{ROOT_STATE}_to_C{STATES[end]}',end=STATES[end],nodes='>'.join('C'+STATES[i] for i in nodes),node_ids=','.join(STATES[i] for i in nodes),reachable=bool(nodes),edge_weights=','.join(str(w[i,j]) for i,j in zip(nodes[:-1],nodes[1:]))))
    csv(pd.DataFrame(paths),d/'paths.csv')
    dump(d/'graph_receipt.json',dict(k=k,n_global=CFG['n_cells'],n_core=b.n_obs,n_components=n,graph_type='umap_fuzzy_connectivity',neighbors_actual=a.uns['neighbors']['params'],paga_model='v1.2',worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    return k
def root_select():
    if (OUT/'roots.csv').exists():return pd.read_csv(OUT/'roots.csv')
    d=OUT/'k15';summ=pd.read_csv(d/'component_summary.csv');ok=summ[(summ.anchor>=3)&(summ.status=='DIFFMAP_READY')].sort_values(['n','component'],ascending=[False,True])
    if ok.empty:raise RuntimeError('ROOT_INSUFFICIENT_COMPONENT; no root invented')
    c=int(ok.iloc[0].component);z=ad.read_h5ad(d/f'component_{c}.h5ad');dc=z.obsm['X_diffmap'][:,1:3].astype(float).copy()
    memory=z.obs.score_memory_progenitor_associated.to_numpy();corr=float(spearmanr(dc[:,0],memory).statistic)
    s1=-1 if corr<0 else 1;dc[:,0]*=s1
    mx=np.max(abs(dc[:,1]));ii=sorted(np.flatnonzero(abs(dc[:,1])==mx),key=lambda i:z.obs_names[i])[0];s2=-1 if dc[ii,1]<0 else 1;dc[:,1]*=s2
    is1=(z.obs.cluster==ROOT_STATE).to_numpy();q1=np.quantile(dc[is1,0],[.05,.25,.5,.75,.8,.95]);q2=np.quantile(dc[is1,1],[.05,.25,.5,.75,.95])
    eligible=is1&(dc[:,0]>=q1[4])&(dc[:,0]<=q1[5])&(dc[:,1]>=q2[0])&(dc[:,1]<=q2[4]);fallback=False
    if eligible.sum()<3:eligible=is1&(dc[:,0]>=q1[0])&(dc[:,0]<=q1[5])&(dc[:,1]>=q2[0])&(dc[:,1]<=q2[4]);fallback=True
    if eligible.sum()<3:raise RuntimeError('ROOT_INSUFFICIENCY_WITH_NONOUTLIER_RULE')
    scale=np.array([q1[3]-q1[1],q2[3]-q2[1]]);scale[scale==0]=1
    used=set();rows=[]
    for r,q in enumerate(CFG['root_quantiles'],1):
        target=np.array([np.quantile(dc[is1,0],q),q2[2]]);dist=np.sum(((dc-target)/scale)**2,axis=1)
        i=min((i for i in np.flatnonzero(eligible) if i not in used),key=lambda i:(dist[i],z.obs_names[i]));used.add(i)
        rows.append(dict(root=r,cell_key=z.obs_names[i],patient=z.obs.patient_unit_id.iloc[i],cluster=ROOT_STATE,component=c,DC1=dc[i,0],DC2=dc[i,1],target_quantile=q,DC1_sign=s1,DC2_sign=s2,memory_rho_before_sign=corr,fallback=fallback,root_basis='exploratory_new_cohort_naive_Tcm_like_endpoint_not_independent_identity_evidence'))
    out=pd.DataFrame(rows);csv(out,OUT/'roots.csv');csv(pd.DataFrame(dict(cell_key=z.obs_names,DC1=dc[:,0],DC2=dc[:,1],eligible=eligible)),OUT/'root_selection_coordinates.csv')
    return out
def value_tables():
    if (OUT/'values_raw.csv').exists():return
    m,_,_=load();mapping=pd.read_csv(ROOT/'export/gene_mapping.csv');x=pd.read_csv(ROOT/'export/selected_logdata.csv.gz',index_col=0).loc[m.index]
    ren=dict(zip(mapping.feature_id,mapping.gene));x=x.rename(columns=ren)
    values=pd.DataFrame(index=m.index);coverage=[]
    for name,p in CFG['programs'].items():
        genes=sorted(set(p['genes']));available=[g for g in genes if g in x]
        values['program:'+name]=m[p['column']] if p['method']=='reuse_frozen_score' else x[available].mean(axis=1) if available else np.nan
        for g in genes:coverage.append(dict(program=name,gene=g,measured=g in x,method=p['method']))
    for g in CFG['contribution_genes']:values['gene:'+g]=x[g] if g in x else np.nan
    for c in CFG['protein_columns']:values['protein:'+c.removeprefix('ADT_CLR_')]=m[c]
    csv(pd.DataFrame(coverage),OUT/'program_gene_coverage.csv')
    definitions=set(pd.read_csv(ROOT/'inputs/definition.csv').gene)
    provenance=[]
    for var in values:
        if var.startswith('program:'):
            name=var.split(':',1)[1];genes=set(CFG['programs'][name]['genes']);overlap=sorted(genes&definitions)
            provenance.append(dict(variable=var,definition_overlap_n=len(overlap),definition_overlap=';'.join(overlap),role='SAME_RNA_DESCRIPTIVE_PROGRAM_NOT_INDEPENDENT_VALIDATION'))
        elif var.startswith('protein:'):
            provenance.append(dict(variable=var,definition_overlap_n=0,definition_overlap='',role='PREEXISTING_ADT_DISPLAY_ONLY_NOT_USED_IN_GRAPH_OR_ROOT'))
        else:
            gene=var.split(':',1)[1];provenance.append(dict(variable=var,definition_overlap_n=int(gene in definitions),definition_overlap=gene if gene in definitions else '',role='PREEXISTING_LEADING_EDGE_DESCRIPTION_NOT_NEW_DE'))
    csv(pd.DataFrame(provenance),OUT/'variable_evidence_provenance.csv')
    vals=values.loc[~m.is_excluded];mean=vals.mean();std=vals.std(ddof=1);vmin=vals.min();vmax=vals.max()
    csv(pd.DataFrame(dict(variable=values.columns,mean=mean.values,sd=std.values,min=vmin.values,max=vmax.values,constant=(std==0).values,all_NA=vals.isna().all().values)),OUT/'scaling_parameters.csv')
    for scale,v in [('raw',values),('zscore',(values-mean)/std.replace(0,np.nan)),('minmax',(values-vmin)/(vmax-vmin).replace(0,np.nan))]:csv(v.reset_index(names='cell_key'),OUT/f'values_{scale}.csv')
    composition=m.groupby(['cluster','patient_unit_id'],observed=True).agg(n=('cell_key','size'),A=('is_A','sum'),B=('is_B','sum')).reset_index();csv(composition,OUT/'state_patient_composition.csv')
def calc_combo(job):
    k,r,root=job;d=OUT/f'k{k}'/f'root{r}';d.mkdir(exist_ok=True)
    if (d/'numeric_receipt.json').exists():return dict(k=k,root=r)
    m,_,_=load();comp=pd.read_csv(OUT/f'k{k}/components.csv').set_index('cell_key');cid=int(comp.loc[root,'component']);fp=OUT/f'k{k}/component_{cid}.h5ad'
    full=m[['cell_key','patient_unit_id','cluster','is_A','is_B','is_excluded','nCount','nFeature']].copy();full['DPT']=np.nan;full['NA_reason']=np.where(m.is_excluded,'CONFIGURED_EXCLUSION','OUTSIDE_ROOT_COMPONENT');full['component']=comp.component.reindex(full.index)
    if not fp.exists():full.loc[comp.index[comp.component==cid],'NA_reason']='FIXED_DIFFMAP_NOT_EVALUABLE'
    else:
        z=ad.read_h5ad(fp);z.uns['iroot']=int(np.flatnonzero(z.obs_names==root)[0]);sc.tl.dpt(z,n_dcs=10,n_branchings=0)
        pt=z.obs.dpt_pseudotime.astype(float).replace([np.inf,-np.inf],np.nan);full.loc[z.obs_names,'DPT']=pt;full.loc[z.obs_names,'NA_reason']=np.where(pt.notna(),'EVALUATED','DPT_NONFINITE')
        assert float(full.loc[root,'DPT'])==0
    csv(full.reset_index(drop=True),d/'all13330_dpt.csv')
    paths=pd.read_csv(OUT/f'k{k}/paths.csv');kderows=[];windows=[];trends=[];status=[];pathmembers=[]
    grid=np.linspace(0,1,201)
    groups={'A':m.is_A,'B':m.is_B,**{'C'+c:m.cluster==c for c in STATES}}
    for g,mask in groups.items():
        x=full.loc[mask,'DPT'].dropna().to_numpy();reason='EVALUATED';density=np.full(len(grid),np.nan);factor=np.nan
        if len(x)<2 or np.ptp(x)==0:reason='INSUFFICIENT_OR_CONSTANT'
        else:
            kernel=gaussian_kde(x,bw_method='scott');density=kernel(grid)+kernel(-grid)+kernel(2-grid);density/=np.trapezoid(density,grid);factor=kernel.factor
        kderows.extend(dict(group=g,n=len(x),DPT=t,density=y,bandwidth_factor=factor,status=reason) for t,y in zip(grid,density))
    csv(pd.DataFrame(kderows),d/'kde.csv')
    vals={s:pd.read_csv(OUT/f'values_{s}.csv',index_col=0).loc[m.index] for s in ['raw','zscore','minmax']}
    for path in paths.itertuples():
        if not path.reachable:continue
        nodes=str(path.node_ids).split(',');mask=m.cluster.isin(nodes)&full.DPT.notna();keys=m.index[mask];x=full.loc[keys,'DPT'].to_numpy()
        pathmembers.extend(dict(path=path.path_id,cell_key=key) for key in keys)
        for start in np.round(np.arange(96)*.01,2):
            end=round(start+.05,2);win=(x>=start)&((x<end) if end<1 else (x<=1));ids=keys[win];n=len(ids);na=int(m.loc[ids,'is_A'].sum());nb=int(m.loc[ids,'is_B'].sum())
            windows.append(dict(path=path.path_id,start=start,end=end,n=n,A=na,B=nb,A_fraction=na/n if n else np.nan,B_fraction=nb/n if n else np.nan,patients=m.loc[ids,'patient_unit_id'].nunique(),small_n_descriptive=n<10,status='EVALUATED' if n else 'EMPTY_WINDOW'))
        for scale,v in vals.items():
            for var in v.columns:
                xy=pd.DataFrame(dict(x=x,y=v.loc[keys,var].to_numpy())).dropna();agg=xy.groupby('x').agg(y=('y','mean'),w=('y','size')).reset_index();reason='EVALUATED';yy=np.full(101,np.nan)
                xx=np.linspace(agg.x.min(),agg.x.max(),101) if len(agg) else np.linspace(0,1,101)
                if len(agg)<3:reason='INSUFFICIENT_UNIQUE_DPT'
                else:
                    try:
                        fit=loess(agg.x.to_numpy(),agg.y.to_numpy(),weights=agg.w.to_numpy().astype(float),span=.5,degree=2,family='gaussian',surface='direct',iterations=1);fit.fit();yy=fit.predict(xx,stderror=False).values
                        if not np.isfinite(yy).all():reason='NONFINITE_LOESS'
                    except (ValueError,RuntimeError) as e:reason='LOESS_NUMERICAL_NA:'+str(e)[:160]
                status.append(dict(path=path.path_id,scale=scale,variable=var,n=len(xy),unique_DPT=len(agg),status=reason))
                trends.extend(dict(path=path.path_id,scale=scale,variable=var,DPT=t,value=y,status=reason) for t,y in zip(xx,yy))
    csv(pd.DataFrame(windows),d/'windows.csv');csv(pd.DataFrame(status),d/'loess_status.csv');csv(pd.DataFrame(trends),d/'loess_values.csv.gz')
    membership=pd.DataFrame(pathmembers);membership['paths_containing_cell']=membership.groupby('cell_key').cell_key.transform('size');csv(membership,d/'path_membership.csv')
    summary=full.assign(group=np.select([m.is_A,m.is_B],['A','B'],default='non_AB')).groupby('group').agg(n=('cell_key','size'),n_DPT=('DPT','count'),DPT_median=('DPT','median'),DPT_q25=('DPT',lambda x:x.quantile(.25)),DPT_q75=('DPT',lambda x:x.quantile(.75))).reset_index();csv(summary,d/'candidate_dpt_summary.csv')
    dump(d/'numeric_receipt.json',dict(k=k,root=r,root_cell=root,root_component=cid,n_DPT=int(full.DPT.notna().sum()),n_excluded_NA=int(m.is_excluded.sum()),n_outside=int((full.NA_reason=='OUTSIDE_ROOT_COMPONENT').sum()),path_n=int(paths.reachable.sum()),loess_not_evaluable=sum(s['status']!='EVALUATED' for s in status),worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    return dict(k=k,root=r)
def graph_figures():
    m,_,u=load();fig,axes=plt.subplots(1,3,figsize=(12,3.7))
    for c in STATES:
        ix=m.cluster==c;axes[0].scatter(u[ix,0],u[ix,1],s=3,c=COLORS[STATES.index(c)],label=f'C{c} (n={ix.sum()})',rasterized=True)
    for ax,g in zip(axes[1:],['is_A','is_B']):
        ax.scatter(u[:,0],u[:,1],s=2,color='#ddd',rasterized=True);ix=m[g];ax.scatter(u[ix,0],u[ix,1],s=7,c='#AA3377',rasterized=True);ax.set_title(f'Frozen {g[3:]} (n={ix.sum()})')
    axes[0].legend(fontsize=6,markerscale=2);axes[0].set_title('Frozen eleven states; all retained')
    for ax in axes:ax.set_xlabel('Frozen UMAP 1');ax.set_ylabel('Frozen UMAP 2')
    fig.suptitle('GSE314596 | 13330 core CD8 | labels unchanged',fontsize=11);fig.tight_layout();fig.savefig(OUT/'candidate_overlay.png',dpi=220);plt.close(fig)
    fig,axes=plt.subplots(2,2,figsize=(9,8))
    centers=np.array([np.median(u[m.cluster==c],axis=0) for c in STATES])
    for row,k in enumerate(CFG['k_values']):
        w=pd.read_csv(OUT/f'k{k}/paga_matrix.csv',index_col=0).to_numpy()
        for col,thr in enumerate([.05,.1]):
            ax=axes[row,col]
            for i in range(len(STATES)):
                for j in range(i+1,len(STATES)):
                    if w[i,j]>=thr:ax.plot(centers[[i,j],0],centers[[i,j],1],lw=.5+3*w[i,j],color='#888',zorder=0);ax.text(*np.mean(centers[[i,j]],axis=0),f'{w[i,j]:.2f}',fontsize=6,color='#555')
            ax.scatter(centers[:,0],centers[:,1],s=[50+(m.cluster==STATES[i]).sum()/2 for i in range(len(STATES))],c=COLORS)
            for i in range(len(STATES)):ax.annotate('C'+STATES[i],centers[i],xytext=(6,6),textcoords='offset points')
            ax.set_title(f'k={k}, display weight ≥{thr:.2f}');ax.set_xlabel('Frozen UMAP node median 1');ax.set_ylabel('Frozen UMAP node median 2')
    fig.suptitle('Global PAGA | undirected connectivity; edge weights are not P values');fig.tight_layout();fig.savefig(OUT/'global_paga.png',dpi=220);plt.close(fig)
    roots=pd.read_csv(OUT/'roots.csv');coords=pd.read_csv(OUT/'root_selection_coordinates.csv').set_index('cell_key');fig,ax=plt.subplots(figsize=(6,5))
    for c in STATES:
        ids=m.index[m.cluster==c].intersection(coords.index);ax.scatter(coords.loc[ids,'DC1'],coords.loc[ids,'DC2'],s=3,c=COLORS[STATES.index(c)],label='C'+c,rasterized=True)
    for r in roots.itertuples():ax.scatter(r.DC1,r.DC2,marker='*',s=130,color='black');ax.annotate(f'root{r.root}',(r.DC1,r.DC2),xytext=(6,6),textcoords='offset points')
    ax.set(xlabel='Oriented nontrivial DC1',ylabel='Oriented DC2',title='k15 root selection | exploratory anchor state memory anchor');ax.legend();fig.tight_layout();fig.savefig(OUT/'root_selection.png',dpi=220);plt.close(fig)
def plot_combo(job):
    k,r,root=job;d=OUT/f'k{k}'/f'root{r}'
    if (d/'plot_receipt.json').exists():return dict(k=k,root=r)
    m,_,u=load();pt=pd.read_csv(d/'all13330_dpt.csv',index_col='cell_key').loc[m.index];paths=pd.read_csv(OUT/f'k{k}/paths.csv');kde=pd.read_csv(d/'kde.csv');win=pd.read_csv(d/'windows.csv');tr=pd.read_csv(d/'loess_values.csv.gz')
    tag=f'GSE314596 | k{k}, root{r} | exploratory ordering, not measured time'
    fig,axes=plt.subplots(1,2,figsize=(11,4.2));axes[0].scatter(u[:,0],u[:,1],s=3,c='#ddd');ix=pt.DPT.notna();im=axes[0].scatter(u[ix,0],u[ix,1],s=4,c=pt.loc[ix,'DPT'],cmap='viridis',rasterized=True);fig.colorbar(im,ax=axes[0],label='Raw DPT (0–1)');axes[0].set(xlabel='Frozen UMAP 1',ylabel='Frozen UMAP 2',title=f'DPT: {ix.sum()}/13330; gray=NA')
    for g in ['A','B']+['C'+STATES[i] for i in range(len(STATES))]:
        z=kde[kde.group==g];axes[1].plot(z.DPT,z.density,label=f'{g} n={int(z.n.iloc[0])}',lw=2 if g in ['A','B'] else 1,alpha=1 if g in ['A','B'] else .65)
    axes[1].set(xlabel='Raw DPT',ylabel='Within-group density (integral=1)',title='Scott KDE; reflected boundaries');axes[1].legend(fontsize=6,ncol=2);fig.suptitle(tag,fontsize=10);fig.tight_layout();fig.savefig(d/'dpt_kde.png',dpi=220);plt.close(fig)
    native_status=[];numeric_heat=[]
    vals={s:pd.read_csv(OUT/f'values_{s}.csv',index_col=0).loc[m.index] for s in ['raw','zscore','minmax']}
    with PdfPages(d/'all_paths_trends_and_native_heatmaps.pdf') as pdf:
        for path in paths.itertuples():
            if not path.reachable:continue
            nodes=str(path.node_ids).split(',');ids=m.index[m.cluster.isin(nodes)&pt.DPT.notna()]
            zwin=win[win.path==path.path_id];fig,axes=plt.subplots(2,1,figsize=(9,5),sharex=True)
            for group in ['A','B']:axes[0].plot((zwin.start+zwin.end)/2,zwin[group+'_fraction'],label=group)
            axes[0].set(ylabel='Fraction of all path-window cells',title=f'{path.nodes} | windows width .05, step .01');axes[0].legend();axes[1].plot((zwin.start+zwin.end)/2,zwin.n,color='#555');axes[1].set(xlabel='Raw DPT',ylabel='Window denominator n');fig.suptitle(tag,fontsize=9);fig.tight_layout();pdf.savefig(fig)
            if k==15 and r==2:fig.savefig(d/f'{path.path_id}_windows.png',dpi=180)
            plt.close(fig)
            for scale,v in vals.items():
                zz=tr[(tr.path==path.path_id)&(tr.scale==scale)];programs=[v for v in vals[scale].columns if v.startswith('program:')]
                fig,axes=plt.subplots(2,3,figsize=(11,6),sharex=True)
                for ax,var in zip(axes.flat,programs):
                    t=zz[zz.variable==var];ax.plot(t.DPT,t.value,color='#4477AA');ax.set_title(var.removeprefix('program:'),fontsize=9);ax.set_xlabel('Raw DPT');ax.set_ylabel(scale)
                fig.suptitle(f'{tag}\n{path.nodes} | Loess span .5 | {scale}',fontsize=10);fig.tight_layout();pdf.savefig(fig)
                if k==15 and r==2:fig.savefig(d/f'{path.path_id}_programs_{scale}.png',dpi=180)
                plt.close(fig)
                # Native Scanpy paga_path includes all six programs and all fixed contribution genes.
                keys=[c for c in v if np.isfinite(v.loc[ids,c]).all()];bad=[c for c in v if c not in keys]
                for var in bad:native_status.append(dict(path=path.path_id,scale=scale,variable=var,status='NA_INPUT_OR_CONSTANT_SCALE'))
                for page in range(0,len(keys),20):
                    pagekeys=keys[page:page+20];a=ad.AnnData(v.loc[ids,pagekeys].to_numpy(),obs=pd.DataFrame({'cluster':pd.Categorical(m.loc[ids,'cluster'],categories=nodes),'dpt_pseudotime':pt.loc[ids,'DPT']},index=ids));a.var_names=pagekeys;a.uns['paga']={'groups':'cluster'}
                    fig,ax=plt.subplots(figsize=(11,max(4,len(pagekeys)*.23+2)))
                    try:
                        frame=sc.pl.paga_path(a,nodes=nodes,keys=pagekeys,n_avg=50,normalize_to_zero_one=False,use_raw=False,show=False,ax=ax,return_data=True)
                        frame.to_csv(d/f'native_{path.path_id}_{scale}_{page//20+1}.csv',index=True,na_rep='NA')
                        for var in pagekeys:native_status.append(dict(path=path.path_id,scale=scale,variable=var,status='EVALUATED'))
                        ax.set_title(f'{path.nodes} | {scale} | native paga_path; state-then-DPT order',fontsize=9)
                    except (ValueError,KeyError,IndexError,TypeError) as e:
                        ax.clear();ax.text(.05,.5,'Native paga_path unavailable: '+str(e)[:150],wrap=True)
                        for var in pagekeys:native_status.append(dict(path=path.path_id,scale=scale,variable=var,status='NATIVE_ERROR:'+str(e)[:150]))
                    fig.suptitle(tag,fontsize=9);fig.tight_layout();pdf.savefig(fig);plt.close(fig)
                # All gene Loess curves in additional pages, three frozen scales.
                genes=[c for c in v if c.startswith(('gene:','protein:'))]
                for page in range(0,len(genes),12):
                    fig,axes=plt.subplots(4,3,figsize=(10,10))
                    for ax,var in zip(axes.flat,genes[page:page+12]):
                        t=zz[zz.variable==var];ax.plot(t.DPT,t.value,lw=1);ax.set(title=var.removeprefix('gene:').removeprefix('protein:'),xlabel='Raw DPT',ylabel=scale)
                    for ax in list(axes.flat)[len(genes[page:page+12]):]:ax.set_visible(False)
                    fig.suptitle(f'{tag}\n{path.nodes} | fixed genes and ADT overlay | {scale}',fontsize=9);fig.tight_layout();pdf.savefig(fig);plt.close(fig)
    csv(pd.DataFrame(native_status),d/'native_paga_path_status.csv');dump(d/'plot_receipt.json',dict(k=k,root=r,complete=True,native_errors=sum(str(s['status']).startswith('NATIVE_ERROR') for s in native_status)))
    return dict(k=k,root=r)
def checks():
    m,_,_=load();qc=[];allpt={};rows=[]
    def ck(name,ok,detail=''):qc.append(dict(check=name,pass_check=bool(ok),detail=str(detail)))
    roots=pd.read_csv(OUT/'roots.csv');ck('three_distinct_roots',roots.cell_key.nunique()==3)
    for k in CFG['k_values']:
        a=ad.read_h5ad(OUT/f'k{k}/global_graph.h5ad');ck(f'k{k}_global_barcode_order',list(a.obs_names)==list(m.index));w=a.uns['paga']['connectivities'].toarray();ck(f'k{k}_paga_symmetric',np.allclose(w,w.T));ck(f'k{k}_paga_bounds',np.all((w>=0)&(w<=1)))
        for r in [1,2,3]:
            d=OUT/f'k{k}/root{r}';pt=pd.read_csv(d/'all13330_dpt.csv',index_col='cell_key').loc[m.index];allpt[f'k{k}_r{r}']=pt.DPT
            ck(f'k{k}r{r}_closure',len(pt)==CFG['n_cells'] and pt.index.is_unique);ck(f'k{k}r{r}_excluded_NA',pt.loc[m.is_excluded,'DPT'].isna().all());ck(f'k{k}r{r}_A_B',pt.is_A.sum()==CFG['n_A'] and pt.is_B.sum()==CFG['n_B'])
            ck(f'k{k}r{r}_finite_bounds',pt.DPT.dropna().between(0,1).all());ck(f'k{k}r{r}_root_zero',pt.loc[roots.set_index('root').loc[r,'cell_key'],'DPT']==0)
            win=pd.read_csv(d/'windows.csv');ck(f'k{k}r{r}_window_fraction',np.allclose(win.loc[win.n>0,'A_fraction'],win.loc[win.n>0,'A']/win.loc[win.n>0,'n']))
            ck(f'k{k}r{r}_empty_NA',win.loc[win.n==0,['A_fraction','B_fraction']].isna().all().all());ck(f'k{k}r{r}_native_no_errors',json.loads((d/'plot_receipt.json').read_text())['native_errors']==0)
            # Recount every window independently from full DPT and frozen labels.
            paths=pd.read_csv(OUT/f'k{k}/paths.csv').set_index('path_id');valid=True
            for t in win.itertuples():
                mask=m.cluster.isin(str(paths.loc[t.path,'node_ids']).split(','))&pt.DPT.ge(t.start)&(pt.DPT.le(1) if t.end==1 else pt.DPT.lt(t.end));valid&=(int(mask.sum())==t.n and int(m.loc[mask,'is_A'].sum())==t.A and int(m.loc[mask,'is_B'].sum())==t.B)
            ck(f'k{k}r{r}_all_window_recount',valid)
            s=pd.read_csv(d/'candidate_dpt_summary.csv');s['k']=k;s['root']=r;rows.append(s)
    corr=[]
    for x,y in itertools.combinations(allpt,2):
        v=pd.concat([allpt[x],allpt[y]],axis=1).dropna();corr.append(dict(run1=x,run2=y,n=len(v),spearman=spearmanr(v.iloc[:,0],v.iloc[:,1]).statistic))
    csv(pd.DataFrame(corr),OUT/'six_combination_concordance.csv');csv(pd.concat(rows),OUT/'six_combination_candidate_summary.csv')
    baseline=json.loads((OUT/'input_hashes_before.json').read_text());post=[]
    for item in baseline:
        p=ROOT/item['path'];same=sha(p)==item['sha256'];post.append({**item,'post_sha256':sha(p),'same':same});ck('input_unchanged:'+item['path'],same)
    csv(pd.DataFrame(post),OUT/'input_hashes_after.csv');csv(pd.DataFrame(qc),OUT/'numeric_qc.csv')
    assert all(x['pass_check'] for x in qc),'Numeric QC failed; inspect, no scientific thresholds changed'
    files=[dict(path=str(p.relative_to(OUT)),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file() and p.name not in ['output_manifest.csv','receipt.json','run.stdout','run.stderr','execution.jsonl']]
    csv(pd.DataFrame(files),OUT/'output_manifest.csv');dump(OUT/'receipt.json',dict(status='NUMERIC_AND_FIGURES_COMPLETE_AWAITING_CONTROLLER_REVIEW',qc_pass=len(qc),qc_fail=0,n_combinations=6,worker_n=2,threads_each=1,core13330_unchanged=True,configured_DPT_exclusion=0))
if __name__=='__main__':
    import multiprocessing as mp
    assert json.loads((ROOT/'environment/receipt.json').read_text())['status']=='ENVIRONMENT_SYNTHETIC_PASS'
    if OUT.name.startswith('logic_preflight'):
        synth();dump(OUT/'receipt.json',dict(status='FULL_SCRIPT_SYNTHETIC_PASS',real_expression_read=False));sys.exit(0)
    if not (OUT/'input_hashes_before.json').exists():
        paths=sorted((ROOT/'inputs').glob('*'))+sorted((ROOT/'export').glob('*.csv*'))+[ROOT/'export/receipt.json']
        dump(OUT/'input_hashes_before.json',[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in paths])
    if not (OUT/'logic_synthetic_pass.json').exists():synth()
    event('SYNTHETIC_LOGIC_PASS')
    with ProcessPoolExecutor(max_workers=2,mp_context=mp.get_context('spawn')) as pool:
        for k in pool.map(graph,CFG['k_values']):event('GRAPH_COMPLETE',k=k)
    roots=root_select();value_tables();event('ROOTS_AND_VALUES_FROZEN',root_keys=roots.cell_key.tolist())
    jobs=[(k,int(r.root),r.cell_key) for k in CFG['k_values'] for r in roots.itertuples()]
    with ProcessPoolExecutor(max_workers=2,mp_context=mp.get_context('spawn')) as pool:
        for result in pool.map(calc_combo,jobs):event('NUMERIC_COMBINATION_COMPLETE',**result)
    if not (OUT/'candidate_overlay.png').exists():graph_figures()
    with ProcessPoolExecutor(max_workers=2,mp_context=mp.get_context('spawn')) as pool:
        for result in pool.map(plot_combo,jobs):event('PLOT_COMBINATION_COMPLETE',**result)
    checks();event('ANALYSIS_COMPLETE')
