"""Read-only synthesis and figures from frozen marker review exports."""
from pathlib import Path
import hashlib, json, html, itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_HARMONY_MARKER_STABILITY_v1/run01'
D=RUN/'remote'; T=ROOT/'results/tables/LUO_HARMONY_MARKER_STABILITY_v1'
F=ROOT/'results/figures/LUO_HARMONY_MARKER_STABILITY_v1'
REPORT=ROOT/'reports/Harmony稳定marker与簇取舍核查_20261023_v1'
assert not (RUN/'delivery_complete.json').exists()
F.mkdir(exist_ok=True)
cfg=json.loads((RUN/'config.json').read_text())
g={b:pd.read_csv(D/f'pair_genes/{b}.csv.gz') for b in cfg['branches']}
ps=pd.read_csv(D/'pair_summary.csv'); details=pd.read_csv(D/'pair_panel_by_batch.csv')
support=pd.read_csv(T/'cluster_support_review.csv')
stable=pd.read_csv(T/'baseline_cluster_stability.csv')
focus=pd.read_csv(T/'focus_marker_summary.csv')
fs=pd.read_csv(T/'focus_sample_support.csv')
cw=pd.read_csv(T/'all_crosswalks.csv')
ctx=pd.read_csv(ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote/cell_context.csv')
def save(x,n): x.to_csv(T/n,index=False,encoding='utf-8-sig')
save(ps,'all_211_pair_summary.csv')

# Independent verification of exported panel statistics against each paired batch.
checks=[]
assert len(ps)==211 and ps.groupby('branch').size().to_dict()=={'H30':78,'H40':78,'H50':55}
for b,x in g.items():
 assert x.groupby('pair_id').size().eq(13777).all()
 for pid,pp in x[x.panel_gene].groupby('pair_id'):
  dd=details[details.pair_id==pid]
  if dd.empty: continue
  mat=dd.pivot(index='sample_batch',columns='gene',values='delta_log2CPM')
  z=pp.set_index('gene').loc[mat.columns]
  med=mat.median(); direction=(np.sign(mat)==np.sign(med)).mean()
  assert np.allclose(med,z.median_delta_log2CPM,atol=1e-10,equal_nan=True)
  assert np.allclose(direction,z.same_direction_fraction,atol=1e-10,equal_nan=True)
  expected=(len(mat)>=3)&(med.abs()>=.5)&(direction>=.75)&(z[['pct_a','pct_b']].max(axis=1)>=.1)
  assert np.array_equal(expected,z.descriptive_filter_pass)
  checks.append({'pair_id':pid,'panel_genes_checked':len(z),'matched_batches':len(mat)})
for (a,b),x in cw.groupby(['version_a','version_b']):
 assert x.intersection.sum()==16323
 assert x.groupby('cluster_a').intersection.sum().equals(x.groupby('cluster_a').cells_a.first())
 assert x.groupby('cluster_b').intersection.sum().equals(x.groupby('cluster_b').cells_b.first())
for b,name in cfg['branches'].items():
 old=pd.read_csv(ROOT/f'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote/labels/{name}.csv')
 new=pd.read_csv(D/f'labels/{b}.csv')
 assert old.barcode.equals(new.barcode)
 assert old.cluster.str.replace('LUO_V1_','',regex=False).equals(new.cluster)
save(pd.DataFrame(checks),'independent_panel_arithmetic_checks.csv')

# Direct focus contrasts, oriented as focus minus comparison cluster.
fd=[]
for b,cl in cfg['focus'].items():
 x=g[b]; x=x[(x.cluster_a==cl)|(x.cluster_b==cl)].copy()
 x['focus_cluster']=cl
 x['other_cluster']=np.where(x.cluster_a==cl,x.cluster_b,x.cluster_a)
 x['focus_minus_other']=np.where(x.cluster_a==cl,x.median_delta_log2CPM,-x.median_delta_log2CPM)
 x['focus_positive_pass']=x.descriptive_filter_pass & (x.focus_minus_other>0)
 fd.append(x[x.panel_gene])
fd=pd.concat(fd);save(fd,'focus_direct_pair_panel.csv')
trio=fd[fd.gene.isin(['TCF7','LEF1','CCR7'])].groupby(['branch','pair_id','focus_cluster','other_cluster']).agg(matched_batches=('matched_batches','first'),matched_sources=('matched_sources','first'),minimum_trio_effect=('focus_minus_other','min'),minimum_trio_direction=('same_direction_fraction','min'),all_three_positive_pass=('focus_positive_pass','all')).reset_index()
save(trio,'focus_direct_trio_support.csv')

# Source-stratified descriptions: no independent donor claim, no new significance tests.
ss=[]
for (b,pid,source,gene),x in details.groupby(['branch','pair_id','dataset','gene'],sort=False):
 med=x.delta_log2CPM.median(); direction=(np.sign(x.delta_log2CPM)==np.sign(med)).mean()
 ss.append(dict(branch=b,pair_id=pid,dataset=source,gene=gene,matched_batches=x.sample_batch.nunique(),median_delta_log2CPM=med,same_direction_fraction=direction,source_direction_effect_support=x.sample_batch.nunique()>=3 and abs(med)>=.5 and direction>=.75))
ss=pd.DataFrame(ss);save(ss,'pair_panel_source_support.csv')

pairmap={'H30__C1__C3':'H40__C1__C3','H30__C4__C10':'H40__C4__C9','H30__C0__C6':'H40__C0__C7','H30__C2__C5':'H40__C2__C5'}
paircommon=[]
for a,b in pairmap.items():
 x=g['H30'].query('pair_id==@a & descriptive_filter_pass & ~ribosomal_mitochondrial').set_index('gene')
 y=g['H40'].query('pair_id==@b & descriptive_filter_pass & ~ribosomal_mitochondrial').set_index('gene')
 z=x.join(y,how='inner',rsuffix='_40');z=z[z.median_delta_log2CPM*z.median_delta_log2CPM_40>0]
 for gene,row in z.iterrows():
  paircommon.append(dict(pair30=a,pair40=b,gene=gene,effect30=row.median_delta_log2CPM,effect40=row.median_delta_log2CPM_40,panel=row.panel_gene))
paircommon=pd.DataFrame(paircommon);save(paircommon,'stable_direct_pair_genes_H30_H40.csv')
allpanel=pd.concat([x[x.panel_gene] for x in g.values()]);save(allpanel,'all_pair_panel_statistics.csv')
tops=pd.concat([x[x.descriptive_filter_pass & ~x.ribosomal_mitochondrial].assign(abs_effect=lambda z:z.median_delta_log2CPM.abs()).sort_values('abs_effect',ascending=False).groupby('pair_id').head(20) for x in g.values()])
save(tops,'all_pairs_top20_descriptive_genes.csv')

# Descriptive boundary means, not a new cell gate or a donor-level test.
bd=pd.read_csv(T/'focus_boundary_expression_by_batch.csv'); boundary=[]
for (b,group,gene),x in bd.groupby(['version','group','gene']):
 boundary.append(dict(version=b,group=group,gene=gene,cells=int(x.cells.sum()),mean_lognorm=np.average(x.mean_lognorm,weights=x.cells),detected_fraction=np.average(x.detected_fraction,weights=x.cells),batches_ge10=int((x.cells>=10).sum())))
boundary=pd.DataFrame(boundary);save(boundary,'focus_boundary_expression_summary.csv')

decisions=[
 ('C0','保留；区分表达状态与细胞类型','应激/即时早期相关表达较高；不能因 H50 吸收部分细胞就与 C6 合并。','不与 C6 直接合并'),
 ('C1','保留分析标签；生物学边界待核查','与 C3 在 25 个批次有差异，H30/H40 同方向通过 446 个非核糖体/线粒体基因；仅 2 个面板 marker，深度差异需注意。','可讨论与 C3 的粗层级分组，暂不合并标签'),
 ('C2','保留状态标签','与 C5 的稳定差异主要涉及 FOS/JUN/HSPA2/NR4A3 等；状态与处理因素尚不能区分。','C2+C5 是较合理的粗层级归并候选，须保留状态子标签'),
 ('C3','保留分析标签；优先核查污染和深度','GZMK/TOX/MS4A1 组合需复核；MS4A1 单基因不能判定 B 细胞或双细胞。','暂不执行 C1+C3 合并'),
 ('C4','暂存；来源相关边界待核查','H30 中 83.4% 来自 GSE198750；面板无稳定正 marker，但有 102 个非核糖体/线粒体正 marker。','不直接与 C10 合并'),
 ('C5','保留状态标签','IL7R/HAVCR2/KLRD1 稳定；与 C2 的差异有 30 个配对批次支持。','可与 C2 放同一粗层级，暂不删除二者差异'),
 ('C6','保留','HLA-DRA/HLA-DRB1/CCL5/NKG7 等稳定；与 C0 在 H30/H40 有 467 个同方向通过的非核糖体/线粒体基因。','不与 C0 直接合并'),
 ('C7','重点保留','TCF7/LEF1/CCR7/SELL/IL7R 跨三版稳定；与每个 H30 簇直接比较均支持核心三基因。','不与 C9 或其他簇合并'),
 ('C8','保留；名称待谱系核验','FCGR3A/GZMB/KLRD1/PRF1/NKG7/CTSW 稳定；细胞毒表达不能单独判定 NK 或 CD8 类型。','暂无直接合并依据'),
 ('C9','保留边界状态，降低独立亚型解释强度','跨 PC 边界不稳定，但与 C0 有 TCF7/LEF1/CCR7/SELL/IL7R 差异；与 C7 也有三基因差异。','不因 H40/H50 吸收而直接并入 C0 或 C7'),
 ('C10','暂存；不作确定独立亚型','样本间 profile 一致性较低；与 C4 有重复差异，但来源、深度及状态因素仍未排除。','不直接执行 H50 式 C4+C10 合并'),
 ('C11','保留程序标签','MKI67/TOP2A 稳定，三版核心细胞保留率 96.5%；增殖程序不等同独立谱系。','后续可与基础状态分层表示，当前不合并'),
 ('C12','保留程序标签，注明来源局限','IFIT1/ISG15 稳定；仅 5 个合格配对批次，均来自 GSE314596。','暂无直接合并依据'),
]
dec=pd.DataFrame(decisions,columns=['H30_cluster','建议','理由','合并意见']).merge(stable[['H30_cluster','H40_cluster','H50_cluster','core_fraction_original','stable_nonribomito_genes','stable_panel']],on='H30_cluster',validate='one_to_one')
save(dec,'cluster_retention_recommendations.csv')
merge_rows=[]
for pid in ['H30__C1__C3','H30__C4__C10','H30__C0__C9','H30__C0__C6','H30__C2__C5','H30__C7__C9','H40__C0__C12','H50__C1__C10']:
 row=ps[ps.pair_id==pid].iloc[0].to_dict();x=allpanel[(allpanel.pair_id==pid)&allpanel.descriptive_filter_pass]
 row['passing_panel']= '; '.join(f'{z.gene} {z.median_delta_log2CPM:+.2f}' for z in x.itertuples())
 row['stable_nonribomito_H30_H40']=int((paircommon.pair30==pid).sum()) if pid in pairmap else np.nan
 merge_rows.append(row)
merge=pd.DataFrame(merge_rows);save(merge,'candidate_merge_evidence.csv')

# Figures: frozen labels and RNA summaries only; none is a rerun UMAP.
font=Path('C:/Windows/Fonts/msyh.ttc')
if font.exists():
 font_manager.fontManager.addfont(str(font));plt.rcParams['font.family']=font_manager.FontProperties(fname=str(font)).get_name()
plt.rcParams.update({'axes.unicode_minus':False,'font.size':10,'figure.facecolor':'white','savefig.facecolor':'white','pdf.fonttype':42})
foot='固定 16,323 个细胞｜49 个 sample_batch ≠ 49 位供体｜Harmony 冻结标签｜2026-10-23 / v1'
def figsave(fig,name):
 fig.text(.02,.015,foot,fontsize=8,color='#536271')
 fig.savefig(F/(name+'.png'),dpi=170,bbox_inches='tight');fig.savefig(F/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(15,7.8))
for ax,b in zip(axes,['H40','H50']):
 x=cw[(cw.version_a=='H30')&(cw.version_b==b)];rows=[f'C{i}' for i in range(13)];cols=sorted(x.cluster_b.unique(),key=lambda z:int(z[1:]))
 m=x.pivot(index='cluster_a',columns='cluster_b',values='recall').loc[rows,cols]
 ax.imshow(m,cmap='Blues',vmin=0,vmax=1,aspect='auto')
 for i in range(len(rows)):
  for j in range(len(cols)):
   if m.iloc[i,j]>=.06:ax.text(j,i,f'{m.iloc[i,j]:.0%}',ha='center',va='center',fontsize=9,color='white' if m.iloc[i,j]>.55 else '#172A3A')
 ax.set(xticks=range(len(cols)),xticklabels=cols,yticks=range(13),yticklabels=rows,title=f'H30 → {b}：原簇细胞去向',xlabel=f'{b} 冻结簇',ylabel='H30 冻结簇')
fig.suptitle('增加 PC 改变部分边界；TCF7/LEF1/CCR7 群主体保留',fontsize=16)
fig.tight_layout(rect=[0,.04,1,.94]);figsave(fig,'01_三版细胞去向')

fig,axes=plt.subplots(1,3,figsize=(16,9.5),sharey=True)
samples=sorted(fs.loc[fs.matched,'sample_batch'].unique());genes=['TCF7','LEF1','CCR7','SELL','IL7R']
cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#e9edef')
for ax,b in zip(axes,cfg['branches']):
 x=fs[fs.version==b].set_index('sample_batch').reindex(samples)
 m=x[[k+'_delta_CPM' for k in genes]].where(np.repeat(x.matched.fillna(False).to_numpy()[:,None],5,axis=1)).to_numpy(float)
 im=ax.imshow(m,cmap=cmap,vmin=-4,vmax=4,aspect='auto')
 ax.set(xticks=range(5),xticklabels=genes,yticks=range(len(samples)),yticklabels=[s.replace('GSE314596_','314596 / ').replace('GSE184073_','184073 / ') for s in samples],title=f'{b} {cfg["focus"][b]}：{int(x.matched.sum())} 个合格批次')
 ax.tick_params(axis='x',rotation=45)
fig.suptitle('样本内：目标群相对其余细胞的 marker 差异',fontsize=16)
fig.text(.02,.045,'颜色 = 配对 log2(CPM+1) 差；每侧 ≥10 细胞；灰色 = 不满足计算门槛，不代表无表达。',fontsize=9)
fig.colorbar(im,ax=axes.ravel().tolist(),fraction=.018,pad=.02,label='目标群 − 其余细胞')
fig.subplots_adjust(left=.18,right=.87,top=.92,bottom=.12,wspace=.12);figsave(fig,'02_目标群逐样本支持')

fig,axes=plt.subplots(1,2,figsize=(14,6.7))
for j,b in enumerate(cfg['branches']):
 z=focus[(focus.version==b)&focus.gene.isin(genes)].set_index('gene').loc[genes]
 axes[0].bar(np.arange(5)+(j-1)*.25,z.median_log2CPM_difference,width=.23,label=f'{b} {cfg["focus"][b]}')
axes[0].set(xticks=range(5),xticklabels=genes,ylabel='样本内 log2(CPM+1) 差的中位数',title='五个 marker 三版均稳定');axes[0].legend()
xx=trio[trio.branch=='H30'].copy();xx['order']=xx.other_cluster.str[1:].astype(int);xx=xx.sort_values('order')
mat=fd[(fd.branch=='H30')&fd.gene.isin(genes)].pivot(index='other_cluster',columns='gene',values='focus_minus_other').loc[xx.other_cluster,genes]
im=axes[1].imshow(mat,cmap='RdBu_r',vmin=-4,vmax=4,aspect='auto')
axes[1].set(xticks=range(5),xticklabels=genes,yticks=range(len(xx)),yticklabels=[f'{x.other_cluster} (n={x.matched_batches})' for x in xx.itertuples()],title='H30 C7 与每个簇直接比较',ylabel='对照簇（n = 配对批次）')
fig.colorbar(im,ax=axes[1],label='C7 − 对照簇');fig.suptitle('重点保留 H30 C7；证据来自 RNA 差异与样本重复',fontsize=16)
fig.tight_layout(rect=[0,.055,1,.93]);figsave(fig,'03_目标群marker与直接对照')

fig,axes=plt.subplots(1,2,figsize=(14,6))
bs=list(cfg['branches']);fsrc=pd.read_csv(T/'focus_source_support.csv');dominant=[];other=[]
for b in bs:
 x=fsrc[fsrc.version==b];dominant.append(int(x.loc[x.dataset=='GSE314596','focus_cells'].sum()));other.append(int(x.loc[x.dataset!='GSE314596','focus_cells'].sum()))
axes[0].bar(bs,dominant,color='#246c8c',label='GSE314596');axes[0].bar(bs,other,bottom=dominant,color='#d5a24a',label='其他四个来源')
for i,(a,b) in enumerate(zip(dominant,other)): axes[0].text(i,a/2,f'{a}\n{a/(a+b):.1%}',ha='center',color='white');axes[0].text(i,a+b+15,f'其他 {b}',ha='center')
axes[0].set(title='目标群细胞高度集中于同一来源',ylabel='细胞数',ylim=(0,1400));axes[0].legend(loc='upper left')
for j,b in enumerate(['H40','H50']):
 x=boundary[(boundary.version==b)&(boundary.group=='added_vs_H30')].set_index('gene').loc[genes]
 axes[1].plot(genes,x.mean_lognorm,'o-',label=f'{b} 新增边界细胞 (n={int(x.cells.iloc[0])})')
x=boundary[(boundary.version=='H30')&(boundary.group=='shared_core')].set_index('gene').loc[genes]
axes[1].plot(genes,x.mean_lognorm,'o-',color='#172a3a',label='三版共同核心 (n=1026)')
axes[1].set(title='新增边界细胞的 TCF7/LEF1/CCR7 均值较低',ylabel='单细胞 log-normalized RNA 均值（描述性）');axes[1].legend(fontsize=8)
fig.suptitle('稳定主体明确；跨来源与边界细胞仍需保留不确定性',fontsize=16)
fig.tight_layout(rect=[0,.055,1,.93]);figsave(fig,'04_来源局限与边界表达')

# Plain Chinese evidence report and browsable index.
def table(df):return df.to_html(index=False,border=0,escape=True,na_rep='未评估',float_format=lambda z:f'{z:.3f}')
overview=[]
for b in cfg['branches']:
 s=support[support.version==b];x=focus[(focus.version==b)&(focus.gene=='TCF7')].iloc[0]
 overview.append({'版本':b,'簇数':len(s),'低于3个配对批次的簇数':int((s.matched_batches<3).sum()),'目标群':cfg['focus'][b],'目标群细胞':int(s.loc[s.cluster==cfg['focus'][b],'cells'].iloc[0]),'目标群合格批次':int(x.matched_batches),'目标群profile相关中位数':float(s.loc[s.cluster==cfg['focus'][b],'median_marker_profile_correlation'].iloc[0])})
ov=pd.DataFrame(overview);save(ov,'version_recommendation_evidence.csv')
pairtab=merge[['pair_id','matched_batches','matched_sources','non_ribo_mito_passing','panel_passing','stable_nonribomito_H30_H40']].rename(columns={'pair_id':'直接对照','matched_batches':'配对批次','matched_sources':'来源数','non_ribo_mito_passing':'通过描述门槛的非核糖体/线粒体基因','panel_passing':'通过面板基因','stable_nonribomito_H30_H40':'30/40同方向共同通过'})
text='''# Harmony 30/40/50 PC：稳定 marker、样本支持与簇取舍核查

日期：2026-10-23。范围：固定现有 16,323 个细胞与三版聚类标签；完成 211 组簇间直接 RNA 对照。未重新聚类、未重算 UMAP、未改正式注释、未覆盖旧结果。

## 推荐结论

当前以 **Harmony 30 PC 为主分析版本，40 PC 为敏感性参照，50 PC 保留为对照**，更稳妥。这是根据本次 marker、成员稳定性和样本支持作出的工作版本建议，并非证明 30 PC 是统计意义上的唯一最优解。H30 也有需要保留不确定性的簇。

理由：重点 TCF7/LEF1/CCR7 群在三版都稳定，30 PC 已足以识别；40/50 PC 没有提供明确的额外生物学验证，却吸收了 H30 的部分可重复边界，并分别出现只有 2/1 个合格配对批次的小簇。50 PC 把 C1/C3、C4/C10 混入更大的簇，但这些原簇之间仍有重复的 RNA 差异。不能把簇更少、UMAP 更松或平均一致性略高直接当作更可靠。

## 重点群：建议保留 H30 C7（H40 C6、H50 C6）

- H30/H40/H50 分别为 1,108 / 1,225 / 1,195 个细胞；三版共同核心 1,026 个，占原 H30 C7 的 92.6%。这是稳定性诊断集合，未作为新的纳入名单。
- H40 保留 H30 C7 的 1,047/1,108（94.5%）；H50 保留 1,057/1,108（95.4%）。H40 新增178、丢失61；H50 新增138、丢失51。主体稳定，边缘归属有变化。
- TCF7、LEF1、CCR7、SELL、IL7R 是三版共同的正向 marker；共同稳定的非核糖体/线粒体正 marker 共 91 个。
- 目标群与其余细胞的样本内对照中，TCF7/LEF1/CCR7 三者在 H30 的21/21、H40的22/22、H50的23/23个合格批次均为正方向。IL7R 为19/21、20/22、21/23。
- 不只做“目标群对其余全部”：H30 C7 与其余12个簇逐一比较，TCF7/LEF1/CCR7 均通过描述门槛；每对有5–21个合格配对批次。H40可评估的11对、H50可评估的9对也都支持这三个 marker；与新增小簇的对照仅2/1批次，不能判定。
- 与最需关注的 C9 直接比较，15个配对批次中，C7−C9 的 TCF7/LEF1/CCR7 中位差分别 +0.93/+2.54/+1.93 log2(CPM+1)，同方向比例分别86.7%/100%/100%。不建议把 C9 直接并入 C7。

**证据局限非常具体**：三版目标群约95.6–95.8%来自 GSE314596。H30的21个、H50的23个合格批次全部来自它；H40仅额外增加 GSE184073 的1个合格批次。去掉 GSE314596 后，分别只剩0/1/0个合格批次，均不足3。GSE314596 的供体身份和疾病字段尚未解决；因此不能写成“21–23位独立患者验证”或“跨五个队列均已验证”。它高于全体细胞81.7%的该来源占比，但现有组织/疾病/平台混杂不允许把来源集中直接归为技术伪影或疾病特异性。

目标群有多基因 T/CD8 表达支持：三版 CD3D 检出约88.7–90.2%，CD3E约93.9–94.4%，CD8A约80.9–81.6%，CD8B约82.8–84.0%；TRDC约0.4–0.5%，LYZ/LST1/MS4A1约3–5%。这些是群体描述，不能替代逐细胞双细胞/污染审核。现有 CD4 列全零，不能据此排除 CD4 混入。本次建议使用“TCF7/LEF1/CCR7 高表达候选群”的描述；尚不能仅凭 RNA 将其认证为功能性干细胞样/Tpex 群。

H30目标群的样本marker profile相关中位数0.811，H40为0.795，H50为0.798（沿用冻结的45基因面板、leave-one-batch-out描述指标）。新增边界细胞的TCF7/LEF1/CCR7平均表达低于共同核心，但这是细胞加权描述，不是独立供体检验，也不表示新增细胞应当删除。没有证据为扩大目标群而优先改用40/50 PC。

## 哪些保留、哪些可讨论归并

这里所有 C 编号以 H30 为准，40/50 对应关系见逐簇表。不同版本同一个数字不代表同一群。

1. 重点保留 C7；保留 C8 的细胞毒表达程序、C11 的 MKI67/TOP2A 程序、C12 的 IFIT1/ISG15 程序。后两者是状态程序，不自动等同独立细胞谱系；C12证据主要来自一个来源。
2. C0/C6 不建议直接合并：29个配对批次中有583个非核糖体/线粒体基因通过描述门槛，H30/H40共同同方向通过467个；HLA-DRA/HLA-DRB1/GZMB/NKG7等存在差异。
3. C1/C3 暂时保留两套分析标签，不直接照搬50 PC合并。25个配对批次中685个非核糖体/线粒体基因通过，H30/H40重复446个，但面板差异只有SELL与HSPA1A；全局nCount中位数2672/3345，nFeature1021/1321。广泛基因差异不能自动升级为两个生物亚型，需核查深度、基因程序及MS4A1信号。可以讨论同一粗层级大类下保留两个状态，但目前不合并正式标签。
4. C4/C10 暂不合并，也不强行认定两个确定亚型。9个配对批次（GSE198750有3、GSE314596有6）存在499个非核糖体/线粒体描述差异；H30/H40重复214个，面板共同为GZMK/GZMB/FOS。来源构成与深度差异仍明显，源内有差异不等于这些因素完全排除。C4/C10的样本profile相关中位数仅0.392/0.398，解释应保守。
5. C9 属于“边界不稳但有表达差异”的群。H40/H50大部分并入应激相关群，但H30中它相对C0的TCF7/LEF1/CCR7/SELL/IL7R较高，15个配对批次支持；与C7又存在直接差异。先保留边界状态，降低独立亚型命名强度，不把它直接并入C0或C7。
6. **C2+C5 是更适合讨论粗层级归并的一对**：共享部分IL7R/HAVCR2/KLRD1表达，直接差异中7个通过面板基因主要是JUN/ATF3/NR4A3/DDIT3/HSPA2/FOS/HSP90AA1。30个配对批次、30/40 PC重复255个非核糖体/线粒体基因，说明状态差异真实存在于当前数据；它究竟来自生物激活还是样本处理尚未解决。若未来需要简化展示，可提议“同一大类 + 两个状态子标签”，这不是证明两者可无损合并，本次未实施。
7. H40 C12（118细胞）与H50 C10（109细胞）不建议升格为正式独立亚型：仅2/1个合格配对批次。大部分来自H30 C0（分别91、85细胞）；若选用对应版本，可作为回归来源大群的候选核查，但0个通过marker是样本不足的结果，不能证明与大群等价。

本次没有一对达到“可以无条件合并正式注释”的证据标准。建议保留当前标签，使用分层描述处理状态，而不是为了让图看起来分开或简洁而合并。

## 怎样计算与怎样理解

已验证：环境先以不读取研究对象的合成示例验证稀疏聚合、配对公式和Seurat入口，随后正式读取冻结RNA counts对象一次。远端资源4 CPU、24 GiB、单worker，原生库最多4线程；避免重复加载对象和嵌套并行。Seurat5.6.0、SeuratObject5.4.0、Matrix1.7.4；完整软件版本及路径见环境回执。

对每一对冻结簇，在每个sample_batch内分别累加原始RNA counts，并计算log2(CPM+1)差；两边各至少10细胞，至少3个配对批次。描述性marker门槛：跨批次中位绝对差≥0.5、同方向比例≥75%、任一簇全局检出比例≥10%。全211对均输出，不按结果挑选对照。旧cluster-v-rest与新cluster-v-cluster分开保存；跨PC稳定marker必须在各自对照中同时通过，簇映射不纯时不能用共同marker证明身份等价。

这是描述性稳定性审核，不输出P值/FDR，不是疾病差异分析。基因数不能当作亚型真实性评分；基因共变、测序深度、低表达零值及来源不平衡仍会影响结果。非核糖体/线粒体基因不等于都具有细胞身份特异性。样本内比较减轻整体来源组成偏差，但不证明批次已完全消除；同批次也可能并非独立供体。聚类本身用过这些表达数据，marker重现是内部支持，不能代替外部验证。没有以任何单基因阈值重定义CD8群或干细胞样群。

已验证：冻结源对象SHA256前后一致，16,323个细胞和三套标签顺序一致，父级导出文件逐一SHA核验；211对45基因面板的中位差/方向/门槛已由本地独立算式核对。正式注释与旧结果未写入。

待验证：供体身份/疾病桥接、目标群跨独立来源重复、C1/C3和C4/C10的深度/污染影响、状态与处理因素的区分、功能性干性。

## 文献解释边界

Tsui等（Nature, 2022）的慢性感染小鼠实验中，CD62L阳性TPEX群也表达Tcf7、Lef1、Ccr7等，但其功能判定同时依赖特定实验背景、额外标志与功能实验。因此，本项目的这组RNA marker支持候选表达状态，不能直接移植该文的功能身份。[原始研究：MYB orchestrates T cell exhaustion and response to checkpoint inhibition](https://www.nature.com/articles/s41586-022-05105-1)。这是解释边界，未引入新的分类门槛。

van den Brink等（Nature Methods, 2017）报告组织解离可诱导细胞亚群的表达变化，因此本报告把处理因素保留为待排查解释，并不据此认定本项目C2/C5差异就是解离伪影。[原始研究：Single-cell sequencing reveals dissociation-induced gene expression in tissue subpopulations](https://www.nature.com/articles/nmeth.4437)。本次核实其出版信息与公开摘要/题名记录，期刊全文页面访问未成功，未声称重新阅读全文。

建议下一步进行什么：先讨论并确认“30 PC主分析 + 保留状态子标签”的展示层级，优先解决GSE314596的供体/疾病身份及C3污染线索；本报告不自动启动这些补充分析，不更改任何正式注释。
'''
(REPORT/'结论与证据.md').write_text(text,encoding='utf-8')
def rel(p):return Path(p).relative_to(ROOT).as_posix()
def link(p,label):
 import os
 return '<a href="'+html.escape(os.path.relpath(p,REPORT).replace('\\','/'),quote=True)+'">'+html.escape(label)+'</a>'
def paras(md):
 import re
 out=[]
 for line in md.splitlines():
  if not line.strip():continue
  if line.startswith('# '):out.append('<h1>'+html.escape(line[2:])+'</h1>')
  elif line.startswith('## '):out.append('<h2>'+html.escape(line[3:])+'</h2>')
  else:
   line=html.escape(line).replace('**','')
   line=re.sub(r'\[([^\]]+)\]\((https://[^\s)]+)\)',r'<a href="\2">\1</a>',line)
   out.append('<p>'+line+'</p>')
 return '\n'.join(out)
body=paras(text)
body+='<h2>版本核查汇总</h2>'+table(ov)
body+='<h2>逐簇建议：分析标签与正式注释分开</h2>'+table(dec)
body+='<h2>重点合并候选的直接证据</h2><p>通过门槛是描述性结果，不是显著性检验。空白为没有对应的独立H40对照，不是零差异。</p>'+table(pairtab)
body+='<h2>对照图</h2>'
for p in sorted(F.glob('*.png')):
 import os
 body+='<figure><img src="'+os.path.relpath(p,REPORT).replace('\\','/')+'" alt="'+html.escape(p.stem)+'"><figcaption>'+html.escape(p.stem)+' · '+link(p.with_suffix('.pdf'),'矢量PDF')+'</figcaption></figure>'
body+='<h2>可复核证据</h2><ul>'
for name,label in [('focus_marker_summary.csv','目标群45基因汇总'),('focus_sample_support.csv','目标群逐样本支持'),('focus_source_support.csv','目标群按来源支持'),('focus_direct_trio_support.csv','目标群与其他簇逐一直接对照'),('cluster_retention_recommendations.csv','逐簇保留/归并建议'),('stable_positive_genes.csv','跨三版共同正marker'),('stable_direct_pair_genes_H30_H40.csv','30/40 PC簇间重复差异'),('candidate_merge_evidence.csv','重点合并候选直接证据'),('pair_panel_source_support.csv','直接对照的来源内方向'),('all_211_pair_summary.csv','全部211对摘要'),('all_pairs_top20_descriptive_genes.csv','每对前20个描述性差异基因'),('all_pair_panel_statistics.csv','全部配对45基因统计'),('input_context_summary.csv','来源/样本/供体身份边界'),('independent_panel_arithmetic_checks.csv','独立公式核对')]:body+='<li>'+link(T/name,label)+'</li>'
for p,label in [(RUN/'config.json','冻结参数'),(D/'R_environment.csv','实际软件与安装路径'),(D/'preflight.json','环境预检回执'),(D/'pairs_complete.json','计算完成与源对象完整性回执'),(RUN/'collection_receipt.json','导出文件校验清单'),(REPORT/'结论与证据.md','纯文本报告')]:body+='<li>'+link(p,label)+'</li>'
body+='</ul><p>原始逐基因直接对照：'+ ' · '.join(link(D/f'pair_genes/{b}.csv.gz',b+' 完整基因表') for b in cfg['branches'])+'</p>'
css='''body{font-family:"Microsoft YaHei",sans-serif;max-width:1280px;margin:40px auto;padding:0 25px;background:#f5f7f9;color:#172a3a;line-height:1.85}h1{font-size:30px}h2{margin-top:42px;border-bottom:2px solid #cddbe3;padding-bottom:8px}p{max-width:1100px}a{color:#12618b}table{display:block;overflow:auto;border-collapse:collapse;background:white;font-size:13px;margin:20px 0}td,th{border:1px solid #d6e0e5;padding:9px;min-width:75px;text-align:left}th{background:#e6eff4}figure{margin:30px 0;background:white;padding:12px;border-radius:8px}img{width:100%;height:auto}figcaption{font-size:13px;color:#536271}@media print{body{background:white;margin:10px}h2{break-after:avoid}figure{break-inside:avoid}}'''
(REPORT/'00_核查结果入口.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Harmony稳定marker与簇取舍核查</title><style>'+css+'</style><body>'+body+'</body></html>',encoding='utf-8')

for x in json.loads((RUN/'parent_manifest.json').read_text()):
 assert hashlib.sha256((ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'/x['name']).read_bytes()).hexdigest()==x['sha256']
for x in json.loads((RUN/'collection_receipt.json').read_text())['manifest']:
 assert hashlib.sha256((D/x['name']).read_bytes()).hexdigest()==x['sha256']
receipt=dict(status='DELIVERY_COMPUTE_PASS',cells=16323,pairs=211,panel_pair_checks=len(checks),panel_gene_checks=sum(x['panel_genes_checked'] for x in checks),frozen_parent_exports_unchanged=True,remote_export_hashes_valid=True,labels_equal_parent=True,recluster=False,reannotation=False,script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
(RUN/'delivery_compute_checks.json').write_text(json.dumps(receipt,indent=2))
print(json.dumps(receipt));print(str(REPORT/'00_核查结果入口.html'))
