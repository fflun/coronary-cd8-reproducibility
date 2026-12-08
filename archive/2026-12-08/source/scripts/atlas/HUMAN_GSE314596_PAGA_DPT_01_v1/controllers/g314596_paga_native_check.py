"""Independent native-table ordering/averaging and cross-scale arithmetic, no model refit."""
import sys,itertools
import numpy as np,pandas as pd
from g314596_paga_control import W,put,progress
A=W/'remote/analysis';params=pd.read_csv(A/'scaling_parameters.csv').set_index('variable')
jobs=[tuple(map(int,s.split(':'))) for s in sys.argv[1:]] if len(sys.argv)>1 else list(itertools.product([15,30],[1,2,3]))
for k,r in jobs:
    d=A/f'k{k}/root{r}';pt=pd.read_csv(d/'all13330_dpt.csv',dtype={'cluster':str});paths=pd.read_csv(A/f'k{k}/paths.csv');rows=[]
    for path in paths.itertuples():
        nodes=str(path.node_ids).split(',');seq=np.concatenate([np.sort(pt.loc[pt.cluster==s,'DPT'].to_numpy()) for s in nodes]);grp=np.concatenate([np.repeat(i,int((pt.cluster==s).sum())) for i,s in enumerate(nodes)])
        ed=np.convolve(seq,np.ones(50)/50,mode='valid');eg=np.convolve(grp,np.ones(50)/50,mode='valid')
        for page in range(1,5):
            frames={s:pd.read_csv(d/f'native_{path.path_id}_{s}_{page}.csv',index_col=0) for s in ['raw','zscore','minmax']}
            raw=frames['raw'];keys=[c for c in raw if c not in ['distance','groups']]
            for scale,g in frames.items():
                assert list(g)==list(raw) and len(g)==len(ed)
                err=max(float(np.max(abs(g.distance-ed))),float(np.max(abs(g.groups-eg))))
                if scale=='zscore':expected=(raw[keys].to_numpy()-params.loc[keys,'mean'].to_numpy())/params.loc[keys,'sd'].to_numpy();err=max(err,float(np.max(abs(g[keys].to_numpy()-expected))))
                if scale=='minmax':expected=(raw[keys].to_numpy()-params.loc[keys,'min'].to_numpy())/(params.loc[keys,'max']-params.loc[keys,'min']).to_numpy();err=max(err,float(np.max(abs(g[keys].to_numpy()-expected))))
                rows.append(dict(k=k,root=r,path=path.path_id,page=page,scale=scale,rows=len(g),variables=len(keys),max_abs_error=err,passed=err<1e-8))
    table=pd.DataFrame(rows);table.to_csv(W/'tables'/f'native_arithmetic_k{k}_root{r}.csv',index=False);assert len(table)==120 and table.passed.all()
    put(W/'receipts'/f'native_arithmetic_k{k}_root{r}.json',dict(status='PASS',checks=len(table),max_abs_error=float(table.max_abs_error.max()),scope='Native path order, 50-cell mean DPT/group annotation, raw/Z/minmax affine consistency',new_model_fits=0));print('NATIVE_PASS',k,r,float(table.max_abs_error.max()),flush=True)
progress('原生热图排序/移动均值/三尺度算术核验完成：'+str(jobs))
