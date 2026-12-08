import itertools,json
import numpy as np,pandas as pd
from g314596_paga_control import W,put,progress
A=W/'remote/analysis';rows=[];pts={}
for k,r in itertools.product([15,30],[1,2,3]):
    p=pd.read_csv(A/f'k{k}/root{r}/all13330_dpt.csv',index_col='cell_key');tag=f'k{k}_root{r}'
    assert len(p)==13330 and p.index.is_unique and p.DPT.notna().all() and p.is_A.sum()==1295 and p.is_B.sum()==1624
    pts[tag]=p.DPT
    for group,mask in [('A',p.is_A),('B',p.is_B),('non_AB',~(p.is_A|p.is_B))]:
        x=p.loc[mask,'DPT'];rows.append(dict(combo=tag,k=k,root=r,group=group,n=len(x),median=x.median(),q25=x.quantile(.25),q75=x.quantile(.75),q95=x.quantile(.95),fraction_below_005=(x<.05).mean()))
cor=[]
for x,y in itertools.combinations(pts,2):
    assert pts[x].index.equals(pts[y].index);cor.append(dict(run1=x,run2=y,n=13330,spearman=pts[x].rank().corr(pts[y].rank())))
pd.DataFrame(rows).to_csv(W/'tables/percell_six_combination_summary.csv',index=False);pd.DataFrame(cor).to_csv(W/'tables/percell_six_combination_concordance.csv',index=False)
put(W/'receipts/percell_six.json',dict(status='PASS',n_cells=13330,n_combinations=6,scope='Completed per-cell DPT tables only; does not assert six full smoothing/plot stages complete',new_model_fits=0))
progress('六份逐细胞DPT已闭合；排序相关和A/B分布表已保存。平滑/绘图完成状态另见STATUS_SNAPSHOT。');print('SIX_PERCELL_PASS')
