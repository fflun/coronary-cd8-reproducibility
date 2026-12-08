from pathlib import Path
import numpy as np, pandas as pd
root=Path(__file__).resolve().parents[2]
out=root/'results/tables/LUO_SIZE_MAPS_v1'
def overlap_summary(g,genes):
    aa=g.a.to_numpy(); bins=pd.qcut(g.library_size,5,labels=False,duplicates='drop').to_numpy()
    w=np.zeros(len(g))
    for k in np.unique(bins):
        sel=bins==k; na=sum(aa&sel);nb=sum(~aa&sel);over=min(na,nb)
        if over:
            w[aa&sel]=over/na;w[~aa&sel]=over/nb
    if w[aa].sum()<10-1.e-8:return []
    out=[]
    for name,wt in [('original',np.ones(len(g))),('depth_matched',w)]:
        vs=[];depth=[]
        for sel in [aa,~aa]:
            wg=wt[sel];d=g.loc[sel];v=d[genes].to_numpy()
            vs.append(np.log2(1+1e6*(wg@v)/(wg@d.library_size.to_numpy())))
            depth.append(np.average(np.log2(d.library_size),weights=wg))
        out.append((name,vs[0]-vs[1],depth[0]-depth[1]))
    return out
if __name__=='__main__':
    test=pd.DataFrame({'a':[True,False]*20,'library_size':np.repeat(np.arange(1,21)*100,2),'gene':np.repeat(np.arange(1,21),2)})
    assert all(np.allclose(v,0) and abs(diff)<1e-12 for _,v,diff in overlap_summary(test,['gene']))
    raw=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/marker_counts.csv').set_index('barcode')
    meta=pd.read_csv(root/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv').set_index('barcode')
    ids=pd.read_csv(root/'results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv',usecols=['barcode']).barcode
    data=raw.loc[ids].join(meta[['new_cluster','sample_batch']]);genes=raw.columns.drop('library_size')
    rows=[]
    for a,b in [('C1','C3'),('C2','C5'),('C7','C9')]:
        sel=data.new_cluster.str.removeprefix('LUO_V1_')
        d=data[sel.isin([a,b])].copy();d['a']=sel[d.index].eq(a)
        pct=np.maximum((d.loc[d.a,genes]>0).mean(),(d.loc[~d.a,genes]>0).mean())
        group=[]
        for s,g in d.groupby('sample_batch'):
            for name,v,dd in overlap_summary(g,genes):
                group.append(pd.DataFrame(dict(pair=a+'/'+b,batch=s,method=name,gene=genes,delta=v,depth_gap=dd)))
        e=pd.concat(group)
        for (name,gene),g in e.groupby(['method','gene']):
            med=g.delta.median();direction=(np.sign(g.delta)==np.sign(med)).mean()
            rows.append(dict(pair=a+'/'+b,method=name,gene=gene,batches=len(g),median=med,direction=direction,passes=bool(len(g)>=3 and abs(med)>=.5 and direction>=.75 and pct[gene]>=.1),median_abs_batch_log2depth_gap=g.depth_gap.abs().median()))
    z=pd.DataFrame(rows);z.to_csv(out/'library_depth_matched_markers.csv',index=False)
    print(z.groupby(['pair','method']).agg(n=('passes','sum'),batches=('batches','first'),depth_gap=('median_abs_batch_log2depth_gap','first')).round(3));print(z[z.gene.isin(['TCF7','LEF1','CCR7','GZMK']) & z.pair.eq('C7/C9')].to_string(index=False))
