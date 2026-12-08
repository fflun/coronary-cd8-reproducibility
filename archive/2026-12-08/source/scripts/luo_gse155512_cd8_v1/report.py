from pathlib import Path
import sys,os,json,html,hashlib,re
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np,pandas as pd
from sklearn.metrics import adjusted_rand_score,silhouette_score
from sklearn.neighbors import NearestNeighbors
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=ROOT/'results/LUO_GSE155512_CD8_v1'
TA=ROOT/'results/tables/LUO_GSE155512_CD8_v1';FI=ROOT/'results/figures/LUO_GSE155512_CD8_v1';RE=ROOT/'reports/GSE155512_CD8逐细胞入口与状态_20261114_v1'
for p in [TA,FI,RE]:p.mkdir(parents=True,exist_ok=True)
flow=pd.read_csv(BASE/'all727_flow.csv.gz',dtype={'sample':str}).set_index('barcode')
raw=pd.read_csv(ROOT/'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01/expanded_marker_counts.csv.gz').set_index('barcode')
lib=pd.read_csv(ROOT/'results/LUO_GSE155512_AUTHOR_v1/run01/exports/marker_counts.csv.gz').set_index('barcode').library_size
genes=['CD3D','CD3E','TRAC','CD8A','CD8B','CD4','TRDC','TRGC2','TCF7','LEF1','CCR7','SELL','CD44','IL7R','NKG7','GZMK','CCL5','PRF1','GZMB','PDCD1','TOX','MKI67','TOP2A']
summary=[];evidence=[];spaces={};labels={};hvgrows=[];receipts={}
for arm,n in [('A',115),('B',187)]:
 run=BASE/arm;ex=run/'exports';done=json.loads((ex/'done.json').read_text());assert done['cells']==n
 assert json.loads((ex/'preflight_exit.json').read_text())['rc']==0 and json.loads((ex/'compute_exit.json').read_text())['rc']==0
 for name,digest in done['hashes'].items():assert hashlib.sha256((run/name).read_bytes()).hexdigest()==digest
 entry=pd.read_csv(run/'fixed_entry.csv.gz').barcode.tolist()
 emb=pd.read_csv(ex/'embedding.csv').set_index('barcode').loc[entry];labs=emb.cluster.astype(str);labels[arm]=labs
 md=flow.loc[entry].copy();md['CD8_analysis_cluster']=labs
 md.to_csv(TA/f'{arm}_fixed_entry_and_new_clusters.csv.gz',compression='gzip')
 observed=raw.loc[entry];export=pd.read_csv(ex/'marker_counts.csv.gz').set_index('barcode').loc[entry]
 verified=0
 for g in observed.columns.intersection(export.columns):
  if g=='library_size' or not pd.api.types.is_numeric_dtype(observed[g]):continue
  m=observed[g].notna();assert np.array_equal(observed.loc[m,g],export.loc[m,g]),g;verified+=m.sum()
 counts=observed[genes];norm=np.log1p(counts.div(lib.loc[entry],axis=0)*1e4)
 for red in ['pca','harmony']:
  p=ex/('embedding.csv' if red=='pca' else 'embedding_harmony.csv');spaces[(arm,red)]=pd.read_csv(p).set_index('barcode').loc[entry].iloc[:,-2:]
 hvg=set(pd.read_csv(ex/'HVG.csv').gene)
 hvgrows.extend([dict(arm=arm,gene=g,in_HVG=g in hvg) for g in genes])
 for cl in sorted(labs.unique(),key=int):
  idx=labs.index[labs.eq(cl)];part=md.loc[idx]
  row=dict(arm=arm,cluster=cl,cells=len(idx),sample_counts=json.dumps(part['sample'].value_counts().to_dict()),parent_TNK_counts=json.dumps(part.new_cluster.value_counts().to_dict()),median_UMI=float(part.nCount_RNA.median()))
  for g in genes:
   v=counts.loc[idx,g].dropna();row[g+'_pct']=float((v>0).mean()) if len(v) else np.nan
  summary.append(row)
  for sample in sorted(md['sample'].unique()):
   inside=md.index[labs.eq(cl)&md['sample'].eq(sample)];outside=md.index[(~labs.eq(cl))&md['sample'].eq(sample)]
   for g in genes:
    a=counts.loc[inside,g].dropna();b=counts.loc[outside,g].dropna()
    delta=np.log2(a.sum()/lib.loc[a.index].sum()*1e6+1)-np.log2(b.sum()/lib.loc[b.index].sum()*1e6+1) if len(a)>=10 and len(b)>=10 else np.nan
    evidence.append(dict(arm=arm,cluster=cl,sample=sample,gene=g,n_available=len(a),n_rest_available=len(b),detected=int((a>0).sum()),pct=float((a>0).mean()) if len(a) else np.nan,delta_CPM=delta))
 receipts[arm]={'cells':n,'clusters':done['clusters'],'verified_observed_values':int(verified),'parent_sha':done['parent_sha']}
summ=pd.DataFrame(summary);summ.to_csv(TA/'state_cluster_evidence.csv',index=False)
pd.DataFrame(evidence).to_csv(TA/'sample_state_marker_support.csv',index=False)
pd.DataFrame(hvgrows).to_csv(TA/'marker_HVG.csv',index=False)
common=labels['A'].index;ari=adjusted_rand_score(labels['A'],labels['B'].loc[common])
pd.crosstab(labels['A'],labels['B'].loc[common],rownames=['A_cluster'],colnames=['B_cluster']).to_csv(TA/'common115_cluster_mapping.csv')
flow.to_csv(TA/'all727_entry_decisions.csv.gz',compression='gzip')
pd.crosstab([flow.new_cluster,flow['sample']],flow.analysis_entry).to_csv(TA/'entry_flow_by_parent_cluster_sample.csv')
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False})
def save(fig,name):
 fig.text(.01,.005,'GSE155512 | A115 / B187 | exploratory CD8 entry | 2026-11-14 | fixed author-code parameter transfer',fontsize=8)
 fig.savefig(FI/(name+'.png'),dpi=170,bbox_inches='tight');fig.savefig(FI/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
fig,axes=plt.subplots(2,4,figsize=(18,9))
for row,arm in enumerate(['A','B']):
 for j,red in enumerate(['pca','harmony']):
  xy=spaces[(arm,red)];labs=labels[arm]
  for k,cats in enumerate([labs,flow.loc[labs.index,'sample']]):
   ax=axes[row,2*j+k]
   for i,cat in enumerate(sorted(cats.unique())):
    color_index=['004','005','006'].index(cat) if k==1 else i
    pts=xy.loc[cats.eq(cat)];ax.scatter(pts.iloc[:,0],pts.iloc[:,1],s=14,color=plt.get_cmap('tab10')(color_index),label=cat)
   ax.set_title(f'{arm} {len(labs)}细胞 · {red}输入\n'+('计算簇' if k==0 else '样本'));ax.set_aspect('equal',adjustable='box');ax.set_xticks([]);ax.set_yticks([]);ax.legend(fontsize=8)
fig.tight_layout(rect=(0,.025,1,1));fig.subplots_adjust(hspace=.32);save(fig,'01_两套入口与双UMAP')
fig,axes=plt.subplots(2,1,figsize=(15,6))
for j,arm in enumerate(['A','B']):
 labs=labels[arm];ax=axes[j]
 for y,cl in enumerate(sorted(labs.unique(),key=int)):
  idx=labs.index[labs.eq(cl)]
  for x,g in enumerate(genes):
   v=raw.loc[idx,g].dropna()
   if len(v):artist=ax.scatter(x,y,s=230*(v>0).mean(),c=[np.log1p(v/lib.loc[v.index]*1e4).mean()],vmin=0,vmax=2,cmap='viridis')
 ax.set_xticks(range(len(genes)),genes,rotation=60,ha='right');ax.set_yticks(range(labs.nunique()),[arm+x for x in sorted(labs.unique(),key=int)]);ax.set_title('面积=可评估细胞检出率；颜色=平均log1p(CP10k)，≥2封顶；缺行按NA')
 ax.set_ylim(-.6,labs.nunique()-.4)
 fig.colorbar(artist,ax=ax)
fig.tight_layout(rect=(0,.035,1,1));save(fig,'02_CD8身份与论文状态marker')
notes='''本轮逐细胞复核后固定两套探索性CD8分析入口，沿用已公开的RNA组合规则，未以TCF7选入或按图形删细胞。B187为扩展入口，A115为较严格的双CD8敏感性对照；A是B的子集。其余540个仍为未决，不等同于确证非CD8。A不覆盖RPE004；B含RPE004的11个面板缺失候选和一个来自TNK簇3的边界候选，不能宣称纯化或最终认证。

两套名单均从核实TNK727父对象的17157基因counts重新开始，重选1500HVG、Scale、PCA50、orig.ident Harmony、Harmony10维/k20/res0.5。保留作者原调用PCA10输入UMAP，并附同簇Harmony10输入对照；均50邻居/min.dist0.5/200轮、seed20260827。预检分别模拟115和187细胞，在实际环境通过后才开始正式拟合。新子层和入口规则为方法适配，原作者没有提供相同的人源逐细胞规则，不能称为完整复刻。

主解释按人颈动脉图3.11：CD8身份下TCF7及CCR7/SELL/CD44组合；NKG7/GZMK/CCL5用于效应对照。小鼠naive的Sell+Ccr7+Cd44−和PVAT的TCF7hi/GZMK/PRF1分型单独作为参照。TCF7阳性不能独自认证stem-like或Tpex，RNA未检出也不能等同于蛋白阴性。

每样本簇内和其余细胞均至少10个才计算描述性CPM对比；小群、单样本和输入缺基因均明确记缺失。A/B之间的差异同时受到成员数量、RPE004缺席和重新选择特征影响，不能称为纯方法对照。UMAP邻居数固定50相当于A的43.5%、B的26.7%，与727细胞时的6.9%不同；仅因参数数值相同不代表平滑程度相同。
'''
(RE/'方法与入口定义.md').write_text(notes,encoding='utf-8')
def rel(p):return Path(os.path.relpath(p,RE)).as_posix()
body='<html lang="zh-CN"><meta charset="utf-8"><title>CD8入口与状态</title><style>body{max-width:1350px;margin:auto;padding:25px;font:16px/1.8 Microsoft YaHei}img{width:100%}table{display:block;overflow:auto;border-collapse:collapse}td,th{font-size:12px;border:1px solid #ccc;padding:6px}pre{white-space:pre-wrap}</style><h1>GSE155512逐细胞CD8入口与内部状态</h1>'
body+=f'<p>A115：{receipts["A"]["clusters"]}簇；B187：{receipts["B"]["clusters"]}簇。共同115细胞聚类ARI={ari:.3f}。簇编号不可直接相互套用，见交叉映射表。</p><pre>'+html.escape(notes)+'</pre>'
explanation=RE/'结果解释.md'
if explanation.exists():body+='<h2>结果解释</h2><pre>'+html.escape(explanation.read_text(encoding='utf-8'))+'</pre>'
for p in sorted(FI.glob('*.png')):body+='<h2>'+p.stem+'</h2><img src="'+rel(p)+'">'
body+='<h2>逐簇证据</h2>'+summ.round(3).to_html(index=False)+'<h2>名单、参数与来源</h2><ul>'
sources=[*TA.glob('*'),BASE/'entry_rules.json',RE/'方法与入口定义.md',ROOT/'reports/GSE155512_TNK727独立重聚类_20261114_v1/论文定义与适配说明.md']
for arm in ['A','B']:sources.extend([BASE/arm/'exports'/name for name in ['config.json','done.json','preflight.json','actual_UMAP_params.json','scientific_sessionInfo.txt']])
for p in sources:body+='<li><a href="'+rel(p)+'">'+html.escape(str(p.relative_to(ROOT)))+'</a></li>'
body+='</ul></html>';(RE/'00_CD8入口与状态结果.html').write_text(body,encoding='utf-8')
assert all((RE/html.unescape(x)).exists() for x in re.findall(r'(?:href|src)="([^"]+)"',body))
diagnostics={}
for arm in ['A','B']:
 for reduction in ['PCA50','Harmony50']:
  x=pd.read_csv(BASE/arm/'exports'/(reduction+'.csv')).set_index('barcode').loc[labels[arm].index].iloc[:,:10].to_numpy()
  nn=NearestNeighbors(n_neighbors=21).fit(x).kneighbors(x,return_distance=False)[:,1:]
  samples=flow.loc[labels[arm].index,'sample'].to_numpy();la=labels[arm].to_numpy()
  diagnostics[arm+'_'+reduction]={'same_sample_k20':float((samples[nn]==samples[:,None]).mean()),'same_cluster_k20':float((la[nn]==la[:,None]).mean()),'cluster_silhouette':float(silhouette_score(x,la)) if len(set(la))>1 else None}
(TA/'high_dimensional_diagnostics.json').write_text(json.dumps(diagnostics,indent=2))
receipts.update(common115_ARI=ari,formal_labels_changed=False,thresholds_changed=False,high_dimensional_diagnostics=diagnostics)
(BASE/'delivery_check.json').write_text(json.dumps(receipts,indent=2))
print(json.dumps(receipts));print(summ[['arm','cluster','cells','sample_counts','parent_TNK_counts','median_UMI','TCF7_pct','CCR7_pct','SELL_pct','CD44_pct','CD8A_pct','CD8B_pct']].round(3).to_string(index=False))
