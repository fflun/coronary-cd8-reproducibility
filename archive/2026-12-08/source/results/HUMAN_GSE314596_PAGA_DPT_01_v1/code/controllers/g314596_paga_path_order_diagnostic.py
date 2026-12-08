import itertools
import numpy as np,pandas as pd
from g314596_paga_control import W,put,progress
A=W/'remote/analysis';rows=[];detail=[]
for k,r in itertools.product([15,30],[1,2,3]):
    pt=pd.read_csv(A/f'k{k}/root{r}/all13330_dpt.csv',dtype={'cluster':str});paths=pd.read_csv(A/f'k{k}/paths.csv');tag=f'k{k}_root{r}'
    for path in paths.itertuples():
        nodes=str(path.node_ids).split(',');g=pt[pt.cluster.isin(nodes)];med=[]
        for pos,state in enumerate(nodes):
            x=g[g.cluster==state];med.append(x.DPT.median());detail.append(dict(combo=tag,path=path.path_id,path_position=pos,state=state,n=len(x),patients=x.patient_unit_id.nunique(),minimum=x.DPT.min(),q25=x.DPT.quantile(.25),median=x.DPT.median(),q75=x.DPT.quantile(.75),maximum=x.DPT.max()))
        mx=g.DPT.max();maxstates=';'.join(sorted(g.loc[g.DPT==mx,'cluster'].unique(),key=int));rows.append(dict(combo=tag,path=path.path_id,nodes=path.nodes,n=len(g),max_DPT=mx,max_DPT_state=maxstates,named_end_state=str(path.end),max_in_named_end=maxstates==str(path.end),state_medians_nondecreasing=bool(np.all(np.diff(med)>=0))))
pd.DataFrame(rows).to_csv(W/'tables/path_DPT_order_diagnostics.csv',index=False);pd.DataFrame(detail).to_csv(W/'tables/path_state_DPT_ranges.csv',index=False)
put(W/'receipts/path_order_diagnostic.json',dict(status='COMPLETE_DESCRIPTIVE_DIAGNOSTIC',paths=len(rows),new_model_fits=0,root_or_state_changes=0));print(pd.DataFrame(rows).query('combo == "k15_root2"').to_string(index=False))
progress('六组合路径与DPT顺序诊断已保存；拓扑末端不等于最大DPT细胞，未据此改根或删状态。')
