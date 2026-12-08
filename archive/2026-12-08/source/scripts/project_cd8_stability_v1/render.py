from pathlib import Path
import sys,json,html
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
R=ROOT/'results/PROJECT_CD8_STABILITY_v1/run01';N=R/'remote';T=ROOT/'results/tables/PROJECT_CD8_STABILITY_v1';F=ROOT/'results/figures/PROJECT_CD8_STABILITY_v1';F.mkdir(parents=True,exist_ok=True)
P=ROOT/'reports/项目CD8状态稳定性_20261114_v1';res=json.loads((R/'assessment.json').read_text())
font=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc');plt.rcParams.update({'font.family':font.get_name(),'axes.unicode_minus':False,'svg.fonttype':'none'})
base=pd.read_csv(N/'BASE_labels_umap.csv.gz').set_index('barcode');ids=base.index;xycols=[c for c in base if 'UMAP' in c.upper()];assert len(xycols)==2
match=pd.read_csv(T/'cluster_match_stability.csv');ari=pd.read_csv(T/'all_partition_ARI.csv');over=pd.read_csv(T/'same_cell_neighbor_overlap.csv')
key=lambda x:int(x.rsplit('C',1)[-1]);palette=plt.get_cmap('tab20');labels=sorted(base.new_cluster.unique(),key=key)
def ari_to(a):return float(ari[(ari.arm_a=='BASE')&(ari.arm_b==a)].iloc[0].ARI)
def save(fig,name):
 for ext in ['png','svg']:fig.savefig(F/(name+'.'+ext),dpi=180,bbox_inches='tight')
 plt.close(fig)
def scatter(ax,z,y):
 for c in labels:
  q=z.loc[y.eq(c)];ax.scatter(q[xycols[0]],q[xycols[1]],s=1.3,color=palette(key(c)),alpha=.7,linewidths=0)
  if len(q):m=q[xycols].median();ax.text(m.iloc[0],m.iloc[1],'B'+str(key(c)),fontsize=9,ha='center',bbox=dict(facecolor='white',alpha=.65,edgecolor='none',pad=1))
 ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([]);ax.spines[['top','right']].set_visible(False);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2')
fig,axs=plt.subplots(1,3,figsize=(15,6));fig.subplots_adjust(bottom=.19,top=.82,wspace=.12)
for ax,a in zip(axs,['BASE','H1','H2']):
 z=pd.read_csv(N/f'{a}_labels_umap.csv.gz').set_index('barcode').loc[ids];scatter(ax,z,base.new_cluster)
 ax.set_title(f'{a} · {res["clusters"][a]}个计算簇'+('' if a=='BASE' else f'\n相对BASE ARI={ari_to(a):.3f}'),fontsize=13)
fig.suptitle('固定细胞和PCA：只改变Harmony初始化',fontsize=19)
fig.text(.05,.035,'各图均按同一BASE成员着色，B编号不是旧H30的C编号；点位直接使用各次UMAP，无旋转或择优。\nGSE314596；12,688细胞/26 sample_batch；基因/HVG/PCA及非种子参数固定；v1/run01。',fontsize=10,color='#476078')
save(fig,'01_fixed_PCA_Harmony')

fig,axs=plt.subplots(1,3,figsize=(15,6));fig.subplots_adjust(bottom=.19,top=.82,wspace=.12)
for ax,a in zip(axs,['BASE','G1','G2']):
 if a=='BASE':y=base.new_cluster
 else:
  y=pd.read_csv(N/f'{a}_labels.csv.gz').set_index('barcode').loc[ids,'new_cluster'];ma=match[match.arm.eq(a)].dropna(subset=['matched_cluster']);lookup=dict(zip(ma.matched_cluster,ma.BASE_cluster));y=y.map(lookup)
 scatter(ax,base,y);ax.set_title(f'{a} · {res["clusters"][a]}个计算簇'+('' if a=='BASE' else f'\n相对BASE ARI={ari_to(a):.3f}'),fontsize=13)
fig.suptitle('固定同一张邻居图：聚类起点也会改变分区',fontsize=19)
fig.text(.05,.035,'三图坐标完全相同；G1/G2只改变Louvain种子，颜色按最大成员匹配对齐BASE。\nB编号是本轮BASE计算簇；不代表独立细胞类型。GSE314596/26 sample_batch，v1/run01。',fontsize=10,color='#476078')
save(fig,'02_fixed_SNN_partitions')

mat=match.pivot(index='BASE_cluster',columns='arm',values='Jaccard').reindex(index=labels,columns=['H0','H1','H2','G1','G2'])
fig,ax=plt.subplots(figsize=(9,9));fig.subplots_adjust(bottom=.14,top=.88);im=ax.imshow(mat,vmin=0,vmax=1,cmap='YlGnBu',aspect='auto')
ax.set_xticks(range(5),['H0 同条件','H1 Harmony','H2 Harmony','G1 固定图','G2 固定图']);ax.set_yticks(range(len(labels)),['B'+str(key(c)) for c in labels])
for i in range(len(mat)):
 for jj in range(5):v=mat.iloc[i,jj];ax.text(jj,i,f'{v:.2f}',ha='center',va='center',color='white' if v>.65 else '#183048')
fig.colorbar(im,ax=ax,label='匹配成员Jaccard（0–1）');ax.set_title('逐簇成员能否复现，比簇数更有信息',fontsize=18,pad=18)
fig.text(.08,.035,'用全局最大重叠的一对一对应；拆分/合并会降低Jaccard，未匹配记0。\n这不是细胞身份准确率，不设置人为“合格线”。同一12,688细胞，v1/run01。',fontsize=10,color='#476078')
save(fig,'03_cluster_stability')

profiles=pd.read_csv(T/'fixed_expression_new_clusters_by_sample.csv.gz')
genes=['CD3D','CD8A','CD8B','TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','MKI67','TOP2A','ISG15','IFIT1','PDCD1','TOX']
q=profiles[profiles.arm.eq('BASE')&profiles.cells.ge(10)&profiles.gene.isin(genes)];m=q.pivot_table(index='gene',columns='cluster',values='mean_log_expression',aggfunc='median').reindex(index=genes,columns=labels)
z=m.sub(m.mean(axis=1),axis=0).div(m.std(axis=1).replace(0,np.nan),axis=0)
fig,ax=plt.subplots(figsize=(12,8));fig.subplots_adjust(bottom=.17,top=.88);cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#d9dde2');im=ax.imshow(z,cmap=cmap,vmin=-2,vmax=2,aspect='auto')
ax.set_yticks(range(len(genes)),genes);ax.set_xticks(range(len(labels)),['B'+str(key(c)) for c in labels]);ax.set_title('固定表达的样本支持：状态命名需结合多marker',fontsize=18,pad=18);fig.colorbar(im,ax=ax,label='各基因跨簇标准化后的相对表达',extend='both')
fig.text(.06,.04,'每样本每簇≥10细胞，先求平均LogNormalize表达，再取样本中位数；颜色按基因跨簇标准化，±2截断。\n灰色为不可评：B11没有达到10细胞的样本；不是零表达。不跨基因比色，不代表显著性或干细胞功能。\n样本统计原值见CSV；GSE314596，v1/run01。',fontsize=10,color='#476078')
save(fig,'04_sample_marker_profiles')
m.to_csv(T/'BASE_sample_median_log_expression.csv');z.to_csv(T/'BASE_marker_plot_zscores.csv')

support=pd.read_csv(T/'new_cluster_sample_support.csv');b=support[support.arm.eq('BASE')].copy();lo=match[match.arm.ne('H0')].groupby('BASE_cluster').Jaccard.min();b['lowest_matched_Jaccard']=b.cluster.map(lo)
b=b.sort_values('cluster',key=lambda s:s.map(key));b.to_csv(T/'BASE_cluster_review_overview.csv',index=False)
de=pd.read_csv(T/'boundary_seed_summary.csv');done={a:json.loads((N/f'{a}_done.json').read_text()) for a in ['H0','H1','H2']}
headline=f'固定PCA与细胞后，Harmony种子得到{res["clusters"]["H0"]}/{res["clusters"]["H1"]}/{res["clusters"]["H2"]}簇；固定同一SNN也得到{res["clusters"]["BASE"]}/{res["clusters"]["G1"]}/{res["clusters"]["G2"]}簇。'
body=f'''<!doctype html><html lang="zh"><meta charset="utf-8"><title>本项目CD8状态稳定性</title><style>body{{max-width:1180px;margin:40px auto;padding:0 24px;font:17px/1.75 "Microsoft YaHei",sans-serif;color:#193247}}h1{{font-size:29px}}img{{width:100%}}table{{border-collapse:collapse;font-size:14px}}td,th{{padding:6px 10px;border:1px solid #ccd8e0}}a{{color:#08758b}}.lead{{background:#e7f4f2;padding:20px}}.note{{color:#536d7c}}</style>
<h1>本项目开始按稳定状态推进</h1><p class="lead">{headline}<br>主要结论：细分区的数量与成员不是唯一解；这不等于没有生物表达差异，也不能单独判定Harmony过校正。将作者缺失细节作为方法局限记录，不再等待更多材料。</p>
<p><a href="冻结设计与项目推进.md">冻结设计</a> · <a href="状态解释与后续主线.md">状态解释与项目主线</a> · <a href="../../results/PROJECT_CD8_STABILITY_v1/run01/config.json">参数</a> · <a href="../../results/PROJECT_CD8_STABILITY_v1/run01/delivery_QA.json">验收回执</a></p>
<h2>这次只检验两段</h2><p>固定既有MINUS642独立比较对象：12,688细胞、14,275基因、2000HVG、标准化表达、PCA30。H0为原种子重放；H1/H2只改Harmony种子；G1/G2只在BASE原SNN上改Louvain种子。无新细胞门、无扫参或选最佳种子；正式对象与标签保留。该入口仍含身份未决者，不称纯CD8终版。</p>
<p>H0与BASE的Harmony最大绝对坐标差为{done['H0']['harmony_max_abs_from_BASE']:.3g}，SNN完全相同：{done['H0']['SNN_exact']}；分区ARI={ari_to('H0'):.6f}。环境与同条件重放单独核查，不能把种子敏感性混称为运行失败。</p>
<h2>几何与分区分别看</h2><img src="../../results/figures/PROJECT_CD8_STABILITY_v1/01_fixed_PCA_Harmony.png"><img src="../../results/figures/PROJECT_CD8_STABILITY_v1/02_fixed_SNN_partitions.png">
<h2>全部分区对应</h2>{ari.to_html(index=False,float_format=lambda x:f'{x:.4f}')}<p>ARI是两个分区的相似程度，不是生物准确率。</p>{over.to_html(index=False,float_format=lambda x:f'{x:.4f}')}
<img src="../../results/figures/PROJECT_CD8_STABILITY_v1/03_cluster_stability.png">{b.to_html(index=False,float_format=lambda x:f'{x:.3f}')}
<p><a href="../../results/tables/PROJECT_CD8_STABILITY_v1/fixed12688_all_partition_crosswalk.csv.gz">逐细胞六分区对应</a> · <a href="../../results/tables/PROJECT_CD8_STABILITY_v1/cluster_match_stability.csv">逐簇成员匹配</a></p>
<h2>重点边界的逐样本变化</h2>{de.to_html(index=False,float_format=lambda x:f'{x:.3f}')}<p class="note">同一旧H30两群、同一细胞和样本；每侧≥10细胞，样本内最多20近邻、两类等权。跨界负值代表相混减少。旧标签不是生物真值。样本字段本轮不自动当作独立患者检验。</p>
<h2>表达证据不因换种子而消失</h2><img src="../../results/figures/PROJECT_CD8_STABILITY_v1/04_sample_marker_profiles.png"><p>所有细胞的counts/标准化表达/HVG/PCA经各分支SHA验证保持不变。固定旧群的marker支持复用上轮结果；按新簇汇总时发生的变化来自成员重分配。没有新增疾病P值或以marker面板强行分群。</p><p><a href="../../results/tables/PROJECT_CD8_STABILITY_v1/fixed_expression_new_clusters_by_sample.csv.gz">六分区×样本×marker证据</a> · <a href="../../results/tables/PROJECT_CD8_STABILITY_v1/reused_fixed_old_marker_support.csv">旧重点边界marker支持</a></p>
<h2>证据边界</h2><p>已验证：同条件回放、固定PCA的Harmony初始化影响、固定SNN的Louvain分区敏感性。尚不能确定：生物连续性、其余身份、深度/污染以及整合偏倚的相对贡献；没有证明选择其他种子更接近真值。仅两个替代种子，不能估计所有可能运行的稳定性分布。本轮结果限主来源固定比较入口，不能直接改写五来源图谱和既有患者模型结论。</p>
<p>R4.5.3/Seurat5.6.0/Harmony2.0.5/umap-learn0.5.12；合成预检后正式执行，三分支各4CPU/32GiB，全部结果保留。作者缺失步骤作为局限公开记录，本项目采用明确的适配版，不宣称完整原法复刻。</p></html>'''
(P/'00_项目状态稳定性.html').write_text(body,encoding='utf-8');print(headline)
