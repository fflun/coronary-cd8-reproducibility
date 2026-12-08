from pathlib import Path
import pandas as pd,numpy as np,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parents[2];task='LUO_HVG_LAMBDA_v1'
run=root/'results'/task/'run01';tab=root/'results/tables'/task;fig=root/'results/figures'/task
data=pd.read_csv(tab/'source_marker_support.csv')
colors=['#4b5662','#009b88','#d6832f'];arms=['baseline','balanced','automatic']
plt.rcParams['font.sans-serif']=['Microsoft YaHei','DejaVu Sans'];plt.rcParams['axes.unicode_minus']=False
f,axes=plt.subplots(1,2,figsize=(12,5.2))
for ax,target in zip(axes,['C7','C8']):
    v=data[(data.target==target)&(data.n_batches>=3)]
    # Show all sources qualifying in any arm; missing contrasts remain gaps.
    labels=v[['source','gene']].drop_duplicates().sort_values(['source','gene'])
    positions={(t.source,t.gene):i for i,t in enumerate(labels.itertuples())}
    for j,arm in enumerate(arms):
        z=v[v.arm==arm];yy=[positions[(p.source,p.gene)]+(j-1)*.18 for p in z.itertuples()]
        ax.scatter(z.median_log2CPM_delta,yy,c=colors[j],s=27,label=['原版','来源平衡','自动 λ'][j])
    ax.axvline(.5,ls=':',color='grey');ax.axvline(0,lw=.7,color='black');ax.set_yticks(range(len(labels)),[f'{p.source}  {p.gene}' for p in labels.itertuples()],fontsize=8)
    ax.set_title(target+' 对应簇与其余细胞');ax.set_xlabel('批次内 log2(CPM+1) 差的中位数');ax.invert_yaxis()
axes[0].legend(fontsize=8);f.suptitle('同来源至少 3 个可配对样本批次 | 15,681 个细胞 | 新簇按条码重叠匹配')
f.tight_layout(rect=(0,0,1,.92));f.savefig(fig/'02_来源marker差异.png',dpi=170);plt.close(f)
ranks=pd.read_csv(run/'balanced/source_ranks.csv')
balanced=pd.read_csv(run/'balanced/hvg.csv');baseline=pd.read_csv(run/'automatic/hvg.csv');orig=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit_HVG.csv')
assert baseline.gene.equals(orig.gene)
ordered=list(dict.fromkeys(ranks.to_numpy().ravel()))[:2000];assert ordered==balanced.gene.tolist()
rows=[]
for ds in ranks:
    gene_set=set(ranks[ds]);others=set().union(*(set(ranks[ds2]) for ds2 in ranks if ds2!=ds));n=(pd.read_csv(run/'cells.csv').dataset==ds).sum()
    rows.append(dict(source=ds,n=n,selected_in_top2000=len(gene_set&set(ordered)),only_this_source_top2000=len((gene_set-others)&set(ordered))))
pd.DataFrame(rows).to_csv(tab/'HVG_source_diagnostics.csv',index=False)
print(pd.DataFrame(rows));print(pd.read_csv(tab/'marker_HVG.csv').pivot(index='gene',columns='arm',values='selected'))
