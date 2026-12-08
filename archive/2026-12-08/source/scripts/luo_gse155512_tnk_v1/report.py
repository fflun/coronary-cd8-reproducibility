from pathlib import Path
import json,html,os,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
os.environ.setdefault('OMP_NUM_THREADS','4')
import numpy as np,pandas as pd
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_score
assert NearestNeighbors(n_neighbors=1).fit(np.eye(3)).kneighbors(np.eye(3),return_distance=False).ravel().tolist()==[0,1,2]
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_GSE155512_TNK_v1/run01'
EX=RUN/'exports';OLD=ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01/exports'
TA=ROOT/'results/tables/LUO_GSE155512_TNK_v1';FI=ROOT/'results/figures/LUO_GSE155512_TNK_v1';RE=ROOT/'reports/GSE155512_TNK727独立重聚类_20261114_v1'
for p in [TA,FI,RE]:p.mkdir(parents=True,exist_ok=True)
done=json.loads((EX/'done.json').read_text());assert done['cells']==727
ev=pd.read_csv(ROOT/'results/tables/LUO_GSE155512_ENTRY_AUDIT_v1/all727_cell_evidence_PREVIEW.csv.gz',dtype={'sample':str}).set_index('barcode')
emb=pd.read_csv(EX/'embedding.csv').set_index('barcode').loc[ev.index];lab=emb.cluster.astype(str);ev['new_cluster']=lab
counts=pd.read_csv(ROOT/'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01/expanded_marker_counts.csv.gz').set_index('barcode').loc[ev.index]
raw=pd.read_csv(OLD/'marker_counts.csv.gz').set_index('barcode').loc[ev.index]
gene_cols=[g for g in counts if g not in ['sample','library_size']]
genes=['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TRDC','TRGC1','TRGC2','NKG7','KLRD1','GNLY','TCF7','CCR7','SELL','CD44','GZMK','CCL5','LEF1','IL7R','PRF1','PDCD1','TOX']
normal=np.log1p(counts[genes].div(raw.library_size,axis=0)*1e4)
clusters=sorted(lab.unique(),key=int)
summ=[];rows=[]
for cl in clusters:
 mask=lab.eq(cl);sub=ev.loc[mask]
 row=dict(cluster=cl,n=int(mask.sum()),samples=int(sub['sample'].nunique()),largest_sample_fraction=float(sub['sample'].value_counts(normalize=True).max()),median_UMI=float(sub.nCount_RNA.median()))
 for field in ['A_core_candidate','B_extended_candidate','direct_T_CD8_support','CD4_RNA_detected','GD_multigene','NK_like_T_weak','competing_core_flag']:
  row[field]=int(sub[field].sum())
 row['TCF7_positive_with_B_candidate']=int((sub.B_extended_candidate & counts.loc[sub.index,'TCF7'].gt(0)).sum())
 for g in ['TCF7','LEF1','CCR7','SELL','CD44','CD8A','CD8B']:row[g+'_pct']=float(counts.loc[mask,g].gt(0).where(counts.loc[mask,g].notna()).mean())
 summ.append(row)
 for sample in ['004','005','006']:
  target=mask&ev['sample'].eq(sample);rest=(~mask)&ev['sample'].eq(sample)
  for g in genes:
   a=counts.loc[target,g].dropna();b=counts.loc[rest,g].dropna()
   delta=np.log2(a.sum()/raw.loc[a.index,'library_size'].sum()*1e6+1)-np.log2(b.sum()/raw.loc[b.index,'library_size'].sum()*1e6+1) if len(a)>=10 and len(b)>=10 else np.nan
   rows.append(dict(cluster=cl,sample=sample,gene=g,available_target=len(a),target_cells=int(target.sum()),detected=int((a>0).sum()),pct=float((a>0).mean()) if len(a) else np.nan,delta_CPM=delta))
summary=pd.DataFrame(summ);summary.to_csv(TA/'cluster_identity_evidence.csv',index=False)
pd.DataFrame(rows).to_csv(TA/'sample_marker_support.csv',index=False)
ev.to_csv(TA/'all727_new_cluster_evidence.csv.gz',compression='gzip')
pd.crosstab(lab,ev['sample']).to_csv(TA/'cluster_sample_counts.csv')
pd.crosstab(lab,ev.category).to_csv(TA/'cluster_candidate_flow.csv')
metrics={};neighbors={}
for name,path in [('parent_PCA',OLD/'PCA50.csv'),('parent_Harmony',OLD/'Harmony50.csv'),('new_PCA',EX/'PCA50.csv'),('new_Harmony',EX/'Harmony50.csv')]:
 x=pd.read_csv(path).set_index('barcode').loc[ev.index].iloc[:,:10].to_numpy()
 nn=NearestNeighbors(n_neighbors=21).fit(x).kneighbors(x,return_distance=False)[:,1:]
 neighbors[name]=nn
 metrics[name]={'cluster_silhouette_descriptive':float(silhouette_score(x,lab)), 'same_cluster_k20':float((lab.to_numpy()[nn]==lab.to_numpy()[:,None]).mean()),'same_sample_k20':float((ev['sample'].to_numpy()[nn]==ev['sample'].to_numpy()[:,None]).mean())}
for a,b in [('parent_PCA','new_PCA'),('new_PCA','new_Harmony')]:metrics[a+'_to_'+b]={'median_k20_retention':float(np.median([len(set(x)&set(y))/20 for x,y in zip(neighbors[a],neighbors[b])]))}
(TA/'high_dimensional_diagnostics.json').write_text(json.dumps(metrics,indent=2))
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False})
def save(fig,name):
 fig.text(.01,.005,'GSE155512 | 727 T/NK | 3 samples | 2026-11-14 | method transfer, seed 20260827',fontsize=8)
 fig.savefig(FI/(name+'.png'),dpi=170,bbox_inches='tight');fig.savefig(FI/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
spaces=[('原全组织坐标中的727细胞',OLD/'embedding.csv'),('新上游：原调用PCA输入UMAP',EX/'embedding.csv'),('新上游：Harmony输入UMAP',EX/'embedding_harmony.csv')]
fig,axes=plt.subplots(2,3,figsize=(15,9))
for j,(title,p) in enumerate(spaces):
 xy=pd.read_csv(p).set_index('barcode').loc[ev.index].iloc[:,-2:]
 for i,cats in enumerate([lab,ev['sample']]):
  for k,cat in enumerate(sorted(cats.unique())):
   pts=xy.loc[cats.eq(cat)];axes[i,j].scatter(pts.iloc[:,0],pts.iloc[:,1],s=8,color=plt.get_cmap('tab10')(k),label=str(cat))
  axes[i,j].set_title(title+('\n新簇标签' if i==0 else '\n样本'));axes[i,j].set_aspect('equal',adjustable='box');axes[i,j].set_xticks([]);axes[i,j].set_yticks([])
  axes[i,j].legend(fontsize=7,ncol=3)
fig.tight_layout(rect=(0,.025,1,1));save(fig,'01_同细胞三种空间与样本')
fig,ax=plt.subplots(figsize=(14,5))
for y,cl in enumerate(clusters):
 for x,g in enumerate(genes):
  vals=counts.loc[lab.eq(cl),g].dropna()
  if len(vals):artist=ax.scatter(x,y,s=280*(vals>0).mean(),c=[normal.loc[vals.index,g].mean()],vmin=0,vmax=2,cmap='viridis')
ax.set_xticks(range(len(genes)),genes,rotation=65,ha='right');ax.set_yticks(range(len(clusters)),['簇'+x for x in clusters]);ax.set_title('点面积=可评估细胞检出比例；色深=平均log1p(CP10k)；原输入缺行不算阴性')
fig.colorbar(artist,ax=ax,label='平均log1p(CP10k)，≥2封顶')
fig.tight_layout(rect=(0,.05,1,1));save(fig,'02_论文与谱系marker')
contract=pd.read_csv(ROOT/'results/tables/LUO_SINGLE_COHORT_v1/marker_contract.csv')
contract=contract.drop(columns=['interpretation'])
contract['current_role']=np.where(contract.group.str.startswith('human_carotid_3.11'),'本次主要人颈动脉状态参照','独立来源参照或补充排查，不并入颈动脉定义')
contract.to_csv(TA/'paper_marker_sources.csv',index=False)
hvg=set(pd.read_csv(EX/'HVG.csv').gene)
coverage=pd.DataFrame({'gene':genes,'in_new_HVG':[g in hvg for g in genes]});coverage.to_csv(TA/'marker_HVG.csv',index=False)
definition='''本次以人颈动脉章节图3.11为主要解释依据。原文PDF48–50（印刷32–34页）写的是提取表达CD8A的细胞亚群后重聚类，没有给出逐细胞CD8A阈值、CD4排除阈值或最终barcode。当前保留727个T/NK上下文细胞，115/187候选仅作参考，不能称为作者最终CD8入口。

人颈动脉TCF7hi群的依据为CD8身份背景、TCF7较高检出和CCR7/SELL/CD44记忆相关组合；原文35.7%是其簇5的观察值，不是我们要达到的阈值。其余效应群描述为CD44+、SELL/CCR7低及NKG7/GZMK/CCL5高。本次不以TCF7单独认证stem-like或Tpex。

小鼠PDF40（印刷24页）区分naive：Sell+Ccr7+Cd44−；Tcf7hi同时具有Cd44/Nkg7效应及Sell/Ccr7/Il7r记忆特征。这是跨物种解释参照，不能把小鼠RNA阴性直接套成当前人细胞门槛。

PVAT PDF58–59（印刷42–43页）由CD3E/NKG7识别TNK，CD8重聚类得5簇，再归为TCF7hi记忆型、GZMK+和PRF1+三种状态；LEF1/TPT1/AIF1为差异支持。它属于另一组织和数据，未并入本次颈动脉入口规则。

作者GSE155512.R（NormalizeData至RunUMAP段）支持1500HVG、PCA50、orig.ident Harmony、Harmony10维/k20/res0.5以及UMAP50邻居/min.dist0.5/200轮。新增T/NK层、固定种子和当前版本为已记录的方法迁移；第二张Harmony输入UMAP为诊断适配。原作者的旧软件环境和最终人源CD8脚本尚缺，不能声明完全复刻。

验收同时检查新簇的多marker、三个样本支持、PCA/Harmony邻居变化和深度。高维同簇邻居率与轮廓系数使用同一聚类标签，属于描述性诊断，不是独立验证；3个样本的marker差异也不等于疾病差异检验。未执行新双细胞或去污染算法。RPE004缺少CD8B/CCR7及γδ面板的问题沿用缺失标记。
'''
findings='''已验证：在相同727个细胞、相同作者显式参数下，重新计算T/NK层特征与上游后，得到5个计算簇。原坐标中混杂的标签在新坐标中更清楚；不能把这5簇等同于论文的CD8状态簇。

新簇0（284细胞）具有最集中的CD8A/B及GZMK、NKG7、CCL5相关证据，RPE005/006内CD8A/B均富集；可作为优先CD8入口复核群，但不整簇自动选入。新簇1（281细胞）富集TCF7/LEF1/CCR7/SELL/IL7R，同时CD4富集、CD8A/B偏低；其记忆信号不能直接认证stem-like CD8。仍保留其中少量具CD8证据的候选逐细胞复核。

新簇2（71细胞）有T/CD8相关证据，但UMI中位数1657，低于簇0的3144.5；先保留为低深度边界，尚无充分证据证明是独立生物状态，也不因深度低直接删除。新簇3（66细胞）NKG7/GNLY/KLRD1与TRDC相关信号强、CD8B弱；优先核查NK/γδ边界，其中52个来自RPE006，不能视作均衡跨样本支持。新簇4（25细胞）TK1、MKI67、TOP2A等增殖证据明显，UMI较高；应作为增殖叠加程序复核，不能凭高UMI判双细胞。目前只有RPE005达到每簇至少10细胞的样本内对比条件。

原PCA至新PCA的20邻居重叠中位数15%，新PCA至新Harmony为80%。重算上游带来的邻居变化大于此次Harmony校正；新PCA同样本近邻比例84.0%，Harmony后67.0%，仍有样本结构。该比例降低不证明批次完全去除，也不能排除真实样本生物差异。聚类在Harmony上计算，较高同簇邻居率及轮廓系数不能当作独立验证。

重新选出的1500个HVG含CCR7、SELL，仍不含TCF7、LEF1；未强行插入marker。论文marker用于身份与状态核查，所用聚类特征由表达变异选择，两者作用不同。

结论：就本次GSE155512三样本的727个T/NK而言，原全组织特征/坐标未充分展示T/NK内部差异，是本次证据支持的一个因素；重新计算后边界更清楚。剩余边界仍涉及CD4/CD8身份、NK/γδ、增殖、深度和样本结构，尚不能量化各因素贡献。结果不能外推为旧16,323个整合CD8细胞紧密的唯一原因，尚未确认一个可直接命名为stem-like CD8的完整簇。

建议下一步：结合新簇与原逐细胞证据，具体复核簇0/2及簇1内CD8候选，明确入口后再做CD8内部重聚类。当前停止于T/NK证据交付；正式注释、正式名单及旧对象未更改。
'''
(RE/'结果解释.md').write_text(findings,encoding='utf-8')
(RE/'论文定义与适配说明.md').write_text(definition,encoding='utf-8')
def rel(p):return Path(os.path.relpath(p,RE)).as_posix()
body='<html lang="zh-CN"><meta charset="utf-8"><title>727个T/NK独立重聚类</title><style>body{max-width:1250px;margin:auto;padding:25px;font:16px/1.8 Microsoft YaHei}img{width:100%}table{border-collapse:collapse;display:block;overflow:auto}td,th{padding:6px;border:1px solid #ccc;font-size:12px}pre{white-space:pre-wrap}</style><h1>727个T/NK独立重聚类与论文定义</h1>'
body+=f'<p>已完成：{done["cells"]}个相同细胞，{done["clusters"]}个计算簇。两张新UMAP共用上游和簇标签；正式CD8入口及stem-like注释尚未确定。</p><h2>结果解释</h2><pre>'+html.escape(findings)+'</pre><h2>论文定义与适配边界</h2><pre>'+html.escape(definition)+'</pre>'
body+='<h2>逐簇证据</h2>'+summary.round(3).to_html(index=False)+'<h2>高维描述性比较</h2><pre>'+json.dumps(metrics,indent=2)+'</pre><h2>marker是否进入新PCA</h2>'+coverage.to_html(index=False)
for p in sorted(FI.glob('*.png')):body+='<h2>'+p.stem+'</h2><img src="'+rel(p)+'">'
body+='<h2>原论文与证据下载</h2><ul>'
for p in list(TA.glob('*'))+[RE/'论文定义与适配说明.md',EX/'done.json',EX/'preflight.json',EX/'config.json',EX/'actual_UMAP_params.json',EX/'scientific_sessionInfo.txt']+[ROOT/f'reports/罗论文逐层方法核对_20261105_v1/evidence/PDF_{n}.txt' for n in [40,48,49,50,58,59]]:
 body+='<li><a href="'+rel(p)+'">'+p.name+'</a></li>'
body+='</ul></html>';(RE/'00_TNK重聚类与论文定义.html').write_text(body,encoding='utf-8')
(RUN/'local_analysis.json').write_text(json.dumps({'cells':727,'clusters':done['clusters'],'new_HVG_state_genes':sorted(hvg&{'TCF7','LEF1','CCR7','SELL','CD44'}),'metrics':metrics},indent=2))
print(summary.to_string(index=False));print(json.dumps(metrics));print('State HVG',sorted(hvg&{'TCF7','LEF1','CCR7','SELL','CD44'}))
