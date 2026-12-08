"""Phase A: source-grounded audit, membership joins and existing-result reuse."""
from pathlib import Path
import json,hashlib,html,shutil
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_LAYER_AUDIT_v1/run01'
TAB=ROOT/'results/tables/LUO_LAYER_AUDIT_v1'
REP=ROOT/'reports/罗论文逐层方法核对_20261105_v1'
for p in [TAB,REP/'assets']:p.mkdir(parents=True,exist_ok=True)
inputs=[]
def read(path):
 p=ROOT/path;inputs.append(dict(path=str(p.relative_to(ROOT)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size));return pd.read_csv(p)
def save(df,name):df.to_csv(TAB/name,index=False,encoding='utf-8-sig')
# Small synthetic check of the only new computation: one-to-one lineage joins and aggregation.
toy=pd.DataFrame({'barcode':['a','b','c'],'sample':['s','s','t'],'decision':['KEEP','HOLD','DROP']})
assert toy.groupby(['sample','decision']).size().sum()==3
assert toy.merge(toy,on='barcode',validate='one_to_one').shape[0]==3
major=read('results/LUO_LAYER_AUDIT_v1/run01/parent_tables/atlas_major_reviewed_v1_cell_labels.csv')
t=read('results/LUO_LAYER_AUDIT_v1/run01/parent_tables/atlas_T_reviewed_v1_cell_labels.csv')
entry=read('results/tables/atlas_CD8_entry_reviewed_v1.csv')
ev=read('results/tables/atlas_CD8_gate01_cell_decisions.csv')
old=read('results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv')
filtered=read('results/LUO_CD4_BOUNDARY_v1/run01/exports/refit.csv')
assert major.barcode.is_unique and t.barcode.is_unique and entry.barcode.is_unique
assert len(major)==262773 and len(t)==49783 and len(entry)==49783
assert set(t.barcode)==set(entry.barcode)==set(ev.barcode)
selected=major[major.major_type_reviewed.eq('T')].copy()
selected['barcode']='atlas_'+selected.barcode
tm=t[t.dataset.ne('GSE184073')].merge(selected[['barcode','dataset','sample_batch','cluster']],on='barcode',suffixes=('_T','_major'),validate='one_to_one')
assert len(tm)==len(selected)==48460
assert tm.dataset_T.equals(tm.dataset_major) and tm.sample_batch_T.equals(tm.sample_batch_major)
assert set(entry.loc[entry.CD8_entry_reviewed_v1.eq('KEEP'),'barcode'])==set(old.barcode)
assert set(filtered.barcode).issubset(set(old.barcode)) and len(filtered)==15681
assert len(set(old.barcode)-set(filtered.barcode))==642
flow=[]
for (ds,s),g in major.groupby(['dataset','sample_batch']):
 for label,sub in g.groupby('major_type_reviewed'):
  route='选入T层' if label=='T' else ('排除于现有T层_保留NK上下文' if label=='NK' else ('待定混合群_未选入T层' if label.endswith('_exclude') else '其他大类_未选入T层'))
  flow.append(dict(layer='L1→L2',dataset=ds,sample_batch=s,decision=route,reason=label,n=len(sub),version='远端当前reviewed_v1逐细胞表',unit='sample_batch非已核供体'))
for (ds,s),g in t[t.dataset.eq('GSE184073')].groupby(['dataset','sample_batch']):flow.append(dict(layer='外部已分选对象→L2',dataset=ds,sample_batch=s,decision='加入T层',reason='既有CD45+ clean_singlet_T对象；不进入全组织分母',n=len(g),version='原有流程',unit='sample_batch非已核供体'))
for (ds,s,d,r),g in entry.groupby(['dataset','sample_batch','CD8_entry_reviewed_v1','CD8_entry_reason_v1']):
 flow.append(dict(layer='L2→L3',dataset=ds,sample_batch=s,decision=d,reason=r,n=len(g),version='冻结CD8_entry_reviewed_v1',unit='sample_batch非已核供体'))
for (ds,s),g in old.groupby(['dataset','sample_batch']):
 removed=~g.barcode.isin(filtered.barcode)
 for flag,reason in [(False,'保留于独立642排除敏感性'),(True,'ADT疑似CD4候选_独立敏感性暂排')]:flow.append(dict(layer='L3固定名单→642敏感性',dataset=ds,sample_batch=s,decision='暂排' if flag else '保留',reason=reason,n=int((removed==flag).sum()),version='既有LUO_CD4_BOUNDARY_v1',unit='sample_batch非已核供体'))
save(pd.DataFrame(flow),'01_逐层逐样本细胞流转.csv')
ledger=entry.merge(t[['barcode','t_annotation_confidence','t_qc_flag_reviewed']],on='barcode',validate='one_to_one').merge(old[['barcode','new_cluster']],on='barcode',how='left',validate='one_to_one')
ledger['in_fixed16323']=ledger.barcode.isin(old.barcode);ledger['in_sensitivity15681']=ledger.barcode.isin(filtered.barcode)
save(ledger,'02_原T簇到H30细胞对应.csv')
save(ledger.groupby(['cluster','CD8_entry_reviewed_v1','new_cluster'],dropna=False).size().reset_index(name='n'),'03_原T簇到H30交叉表.csv')
save(major.groupby(['dataset','major_type_reviewed']).size().reset_index(name='n'),'04_大类来源支持.csv')
save(t.groupby(['cluster','t_subtype_reviewed','dataset']).agg(n=('barcode','size'),sample_batches=('sample_batch','nunique')).reset_index(),'05_T层来源支持.csv')
q=ev[['barcode','dataset','sample_batch','nCount_RNA','nFeature_RNA','percent_mt']].copy()
q['paper_UMI_ge1000']=q.nCount_RNA.ge(1000);q['paper_gene_lt500']=q.nFeature_RNA.lt(500);q['paper_mt_ge10']=pd.to_numeric(q.percent_mt,errors='coerce').ge(10)
save(q.groupby(['dataset','sample_batch']).agg(n=('barcode','size'),paper_UMI_ge1000=('paper_UMI_ge1000','sum'),paper_gene_lt500=('paper_gene_lt500','sum'),paper_mt_ge10=('paper_mt_ge10','sum')).reset_index(),'06_论文文字阈值现有T层影响_仅描述不筛除.csv')
localgate=read('results/tables/atlas_major_reviewed_v1_gate.csv').set_index('metric').value
observed={'n_cells':len(major),'n_clusters':major.cluster.nunique(),'n_excluded_mixed':int(major.major_type_reviewed.str.endswith('_exclude').sum()),'cluster24_T':int((major.cluster.eq(24)&major.major_type_reviewed.eq('T')).sum()),'cluster24_Dendritic':int((major.cluster.eq(24)&major.major_type_reviewed.eq('Dendritic')).sum()),'cluster24_excluded':int((major.cluster.eq(24)&major.major_type_reviewed.str.endswith('_exclude')).sum())}
save(pd.DataFrame([dict(metric=k,local_legacy_gate=int(localgate[k]),remote_current_cell_table=v,consistent=int(localgate[k])==v) for k,v in observed.items()]),'07_父层旧回执与当前表差异.csv')
concs=[]
for layer,f in [('L1','atlas_cluster_x_sample_concentration.csv'),('L2','atlas_T_cluster_x_sample_concentration.csv')]:
 x=read('results/LUO_LAYER_AUDIT_v1/run01/parent_tables/'+f);x['layer']=layer;concs.append(x)
save(pd.concat(concs),'08_旧簇样本集中度.csv')
summary=dict(status='PHASE_A_AUDIT_COMPLETE_REPRODUCTION_NOT_STARTED',whole=262773,T_from_whole=48460,NK_outside_T=5936,sorted_added=1323,T_total=49783,T_batches=int(t.sample_batch.nunique()),whole_batches=int(major.sample_batch.nunique()),entry=entry.CD8_entry_reviewed_v1.value_counts().to_dict(),sensitivity=15681,all_T_UMI_ge1000=int(q.paper_UMI_ge1000.sum()),all_T_UMI_ge1000_fraction=float(q.paper_UMI_ge1000.mean()),parent_T_barcode_join_exact=True,fixed_CD8_barcode_join_exact=True,old_major_gate_conflict=True,real_data_fit_started=False,new_scientific_threshold_applied=False)
(RUN/'audit_summary.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'input_manifest.json').write_text(json.dumps(inputs,ensure_ascii=False,indent=2),encoding='utf-8')
for name,path in {'major_legacy.png':'results/figures/FigA_atlas_major_reviewed_v1_UMAP.png','T_legacy.png':'results/figures/FigA_T_reviewed_v1_subtype_UMAP.png','CD8_existing.png':'reports/发表论文原图与本项目CD8并排_20261104_v1/assets/our.png'}.items():shutil.copy2(ROOT/path,REP/'assets'/name)
print(json.dumps(summary,ensure_ascii=False,indent=2))
