from pathlib import Path
import pandas as pd,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
root=Path(__file__).resolve().parents[2];task='LUO_HVG_LAMBDA_v1'
run=root/'results'/task/'run01';tab=root/'results/tables'/task;fig=root/'results/figures'/task
for p in [tab,fig]:p.mkdir(parents=True,exist_ok=True)
base=root/'results/LUO_CD4_BOUNDARY_v1/run01/exports'
def readbc(p):
    z=pd.read_csv(p).set_index('barcode');assert z.index.is_unique;return z
cells=readbc(run/'cells.csv');old=readbc(root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv').loc[cells.index].new_cluster.str.removeprefix('LUO_V1_')
cnt=readbc(base/'marker_counts.csv').loc[cells.index]
progs={'C7':['TCF7','LEF1','CCR7'],'C8':['NKG7','GZMB','PRF1']}
names={'baseline':'全局 HVG · 固定 λ','balanced':'按来源平衡 HVG · 固定 λ','automatic':'全局 HVG · 自动 λ'}
files={'baseline':base/'refit.csv',**{a:run/a/'fit.csv' for a in ['balanced','automatic']}}
summary=[];detail=[];batches=[];cov=[];hv=[];all_labels=[]
plt.rcParams['font.sans-serif']=['Microsoft YaHei','DejaVu Sans'];plt.rcParams['axes.unicode_minus']=False
f,axes=plt.subplots(2,3,figsize=(13,8));pal={'C7':'#008373','C8':'#384ba0','C9':'#d78320','其余':'#cbd0d6'}
for j,(arm,path) in enumerate(files.items()):
    z=readbc(path);assert cells.index.equals(z.index) and np.isfinite(z.iloc[:,1:]).all().all()
    new=z.iloc[:,0].str.removeprefix('LUO_V1_'); labels=pd.crosstab(old,new)
    hvg=pd.read_csv(base/'refit_HVG.csv' if arm=='baseline' else run/arm/'hvg.csv').gene
    for g in [*progs['C7'],*progs['C8'],'GZMK','SELL','IL7R']: hv.append(dict(arm=arm,gene=g,selected=g in set(hvg)))
    match={}
    for target in ['C7','C8','C9','C1','C3','C2','C5']:
        a=labels.loc[target];union=a.sum()+labels.sum()-a
        best=(a/union).idxmax();choose=new==best;match[target]=best
        summary.append(dict(arm=arm,target=target,cluster=best,n_target=a.sum(),n_best=choose.sum(),shared=a[best],retention=a[best]/a.sum(),purity=a[best]/choose.sum(),jaccard=a[best]/union[best]))
        if target not in progs:continue
        genes=progs[target]; eligible=[]
        for (ds,s),idx in cells.groupby(['dataset','sample_batch']).groups.items():
            inside=idx[choose.loc[idx].to_numpy()];outside=idx[~choose.loc[idx].to_numpy()]
            if min(len(inside),len(outside))<10:continue
            z1=cnt.loc[inside];z0=cnt.loc[outside]
            d=np.log2(1+1e6*z1[genes].sum()/z1.library_size.sum())-np.log2(1+1e6*z0[genes].sum()/z0.library_size.sum())
            for gene in genes:
                batches.append(dict(arm=arm,target=target,source=ds,batch=s,n_in=len(inside),n_rest=len(outside),gene=gene,delta=d[gene],pos_in=(z1[gene]>0).sum(),pos_rest=(z0[gene]>0).sum()))
        sub=pd.DataFrame([r for r in batches if r['arm']==arm and r['target']==target])
        for ds,idx in cells.groupby('dataset').groups.items():
            chunk=sub[sub.source==ds];gn=chunk.batch.nunique();calls=[]
            for g in genes:
                gs=chunk[chunk.gene==g];effect=gs.delta.median();direction=(gs.delta>0).mean()
                detect=max(gs.pos_in.sum()/max(1,gs.n_in.sum()),gs.pos_rest.sum()/max(1,gs.n_rest.sum()))
                yes=gn>=3 and effect>=.5 and direction>=.75 and detect>=.1;calls.append(yes)
                detail.append(dict(arm=arm,target=target,source=ds,gene=g,n_batches=gn,median_log2CPM_delta=effect,frac_positive=direction,detection=detect,passes=yes))
            cov.append(dict(arm=arm,target=target,source=ds,cluster_cells=choose.loc[idx].sum(),eligible_batches=gn,supported_genes=sum(calls),program_supported=all(calls),coverage='qualified' if gn>=3 else 'insufficient'))
    all_labels.append(pd.DataFrame(dict(arm=arm,barcode=z.index,actual=new.to_numpy())))
    for ax,colors in zip(axes[:,j],[old,new.map({v:k for k,v in match.items() if k in ['C7','C8']})]):
        cats=colors.where(colors.isin(pal),'其余').fillna('其余')
        for c in ['其余','C9','C7','C8']:
            idx=cats.eq(c);ax.scatter(z.loc[idx].iloc[:,1],z.loc[idx].iloc[:,2],s=1.5 if c=='其余' else 2.2,c=pal[c],alpha=.45 if c=='其余' else .85,linewidths=0,rasterized=True)
        ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([])
    axes[0,j].set_title(names[arm],fontsize=12)
axes[0,0].set_ylabel('原 C7、C8、C9');axes[1,0].set_ylabel('新簇中最接近 C7、C8 的簇')
f.legend([Line2D([],[],marker='o',color=c,linestyle='') for c in pal.values()],list(pal),loc='lower center',ncol=4)
f.suptitle('同一批 15,681 个细胞 | 五个人血管队列 | Harmony 30 维及固定 UMAP')
f.subplots_adjust(top=.90,bottom=.09,hspace=.10,wspace=.07);f.savefig(fig/'01_三版本UMAP.png',dpi=170);plt.close(f)
for name,rows in [('cluster_match',summary),('source_marker_support',detail),('paired_batches',batches),('source_coverage',cov),('marker_HVG',hv)]:
    pd.DataFrame(rows).to_csv(tab/(name+'.csv'),index=False)
print(pd.DataFrame(summary).query("target in ['C7','C8','C9']").round(3).to_string(index=False))
print(pd.DataFrame(cov).query('eligible_batches>=3').to_string(index=False))
f,axes=plt.subplots(1,3,figsize=(13.5,4.9));colors=plt.get_cmap('tab20').colors
order=np.random.default_rng(20260827).permutation(len(cells))
for ax,(arm,path) in zip(axes,files.items()):
    z=readbc(path).loc[cells.index];uv=z.iloc[:,1:3].to_numpy()
    ax.scatter(*uv[order].T,c=[colors[int(k[1:])] for k in old.iloc[order]],s=2,alpha=.7,linewidths=0,rasterized=True)
    for k in ['C1','C2','C3','C5','C7','C8','C9']:
        xx,yy=np.median(uv[old.eq(k)],axis=0)
        ax.text(xx,yy,k,ha='center',fontsize=8,bbox=dict(facecolor='white',alpha=.72,edgecolor='none',pad=.3))
    ax.set_aspect('equal');ax.set_title(names[arm]);ax.set_xticks([]);ax.set_yticks([])
f.legend([Line2D([],[],marker='o',linestyle='',color=colors[k]) for k in range(13)],[f'C{k}' for k in range(13)],loc='lower center',ncol=13,frameon=False,fontsize=8)
f.suptitle('三种拟合下的原 H30 边界 | 同一批 15,681 个细胞、同一配色与点大小')
f.subplots_adjust(top=.88,bottom=.10,left=.02,right=.98,wspace=.08);f.savefig(fig/'00_全部原簇对照.png',dpi=170);plt.close(f)
