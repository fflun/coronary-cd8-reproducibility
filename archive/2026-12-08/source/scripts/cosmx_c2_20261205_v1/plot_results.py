from preflight_and_prepare import RUN,TAB,FIG
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager,FontProperties
fontManager.addfont('C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name(),
 'axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'path'})
palette=['#BF563B','#4B8A91','#7A769E']
def save(fig,name):
 fig.savefig(FIG/(name+'.png'),dpi=300,facecolor='white')
 fig.savefig(FIG/(name+'.svg'),facecolor='white')
 plt.close(fig)

fc=pd.read_csv(TAB/'T07_reference_vs_query_gene_contrasts.csv').set_index('gene')
cl=pd.read_csv(TAB/'T03_primary_cell_clusters.csv')
cross=pd.read_csv(TAB/'T15_old_early_like_cluster_crosswalk.csv')
fig=plt.figure(figsize=(14,8.8));gs=fig.add_gridspec(2,2,width_ratios=[1.05,1],hspace=.47,wspace=.32,left=.1,right=.96,top=.83,bottom=.14)
fig.suptitle('空间数据按 C2 逻辑重算：有相关信号，尚未确认对应群',fontsize=19,x=.51,y=.97)
fig.text(.1,.9,'冻结主队列 C2：2,153 个  |  CosMx 重度供体：369 个严格 CD8 入口  |  区域标签未参与聚类',fontsize=11,color='#555555')
ax=fig.add_subplot(gs[:,0]);genes=['TCF7','CCR7','SELL','CD44','IL7R','NKG7','GZMK','CCL5','GZMB','PRF1','GNLY'];y=np.arange(len(genes))
ax.barh(y-.19,fc.loc[genes,'reference_C2_vs_rest_log2FC'],height=.35,color='#346E93',label='原 C2 vs 其他 CD8')
ax.barh(y+.19,fc.loc[genes,'query_cluster0_vs_rest_log2FC'],height=.35,color=palette[0],label='空间簇 0 vs 其余入口')
ax.set_yticks(y,genes);ax.invert_yaxis();ax.axvline(0,color='#666666',lw=.8);ax.set_xlabel('组内相对表达差异：log2 比值（均值 CP10k + 1）');ax.set_title('A  早期信号相符，但效应信号方向不一致',loc='left',fontsize=12,pad=15)
ax.set_ylim(11.6,-.6);ax.legend(loc='lower left',fontsize=9,frameon=False);ax.grid(axis='x',alpha=.15);ax.set_axisbelow(True)
ax=fig.add_subplot(gs[0,1])
for k in range(3):
 d=cl[cl.cluster==k];ax.scatter(d.umap_1,d.umap_2,s=22,alpha=.8,color=palette[k],label=f'空间簇 {k}（{len(d)}）',linewidths=0)
ax.set_title('B  独立上游聚类；UMAP 仅用于展示',loc='left',fontsize=12,pad=15)
ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2');ax.legend(frameon=False,fontsize=9,loc='best');ax.set_xticks([]);ax.set_yticks([])
ax=fig.add_subplot(gs[1,1]);x=cross[cross.scope=='all3_sections_descriptive'].pivot(index='cluster',columns='old_early_like',values='n').sort_index()
bars=ax.bar(x.index.astype(str),x[1],color='#346E93',label='符合原早期样规则')
ax.bar(x.index.astype(str),x[0],bottom=x[1],color='#D9DDE3',label='不符合原早期样规则')
for i,r in x.iterrows():
 ax.text(int(i),r[1]/2,str(int(r[1])),ha='center',va='center',color='white',fontsize=11)
 ax.text(int(i),r.sum()+4,str(int(r.sum())),ha='center',fontsize=11)
ax.set_ylim(0,240);ax.set_title('C  原早期样细胞与新簇并不等同',loc='left',fontsize=12,pad=15)
ax.set_xlabel('新空间簇编号（与主队列编号无对应含义）');ax.set_ylabel('细胞数');ax.legend(frameon=False,fontsize=9,loc='upper right')
fig.text(.1,.055,'解读：簇 0 是待核实的混合候选，不能整簇改名为 C2；未确认对应群也不等于组织中没有目标细胞。',fontsize=11,color='#333333')
fig.text(.1,.025,'来源：GSE277441 与冻结冠脉 C2；人源图 3.11 方法迁移适配版；2026-12-05 v1。表达比值仅比较各数据内部，跨平台不直接比较绝对值。',fontsize=8.7,color='#666666')
save(fig,'Fig01_C2_identity_correspondence')

regs=pd.read_csv(TAB/'T13_region_counts_by_definition.csv');regs=regs[regs.scope=='section3_primary']
nb=pd.read_csv(TAB/'T19_diagnostic_neighborhood_BH.csv');nb=nb[nb.contrast=='diagnostic_cluster0']
zones=['1_Adv_ELS_Aggregate','3_Adv_NonAggregate','5_Plaque_Intima'];labels=['外膜淋巴聚集区','非聚集外膜','斑块内部']
z=pd.read_csv(RUN/'inputs/Severe_QC_allsections_frozen_zones.csv.gz');z=z[z.section_id==3]
fig=plt.figure(figsize=(14,9.6));gs=fig.add_gridspec(2,2,hspace=.58,wspace=.38,left=.1,right=.96,top=.84,bottom=.12)
fig.suptitle('空间差异仍存在；能否归为 C2，需要身份依据',fontsize=19,x=.51,y=.97)
fig.text(.1,.9,'单个重度冠脉供体，第 3 横断面；保持既有质控与分区。本图新簇结果均为诊断性对照。',fontsize=11,color='#555555')
ax=fig.add_subplot(gs[0,0]);xx=np.arange(3)
for off,definition,color,label in [(-.19,'frozen_early_like','#346E93','原早期样规则'),(.19,'mixed_cluster0_DIAGNOSTIC_NOT_C2',palette[0],'新空间簇 0（尚非 C2）')]:
 d=regs[regs.definition==definition].set_index('zone').loc[zones]
 ax.bar(xx+off,100*d.fraction,.35,color=color,label=label)
 for j,(_,r) in enumerate(d.iterrows()):ax.text(j+off,100*r.fraction+1.8,f'{r.fraction:.1%}\n{int(r.positive)}/{int(r.CD8_denominator)}',ha='center',fontsize=9)
ax.set_xticks(xx,labels,fontsize=10);ax.set_ylim(0,112);ax.set_ylabel('占同区域严格 CD8 入口的比例（%）');ax.set_title('A  换定义后，统计对象明显不同',loc='left',fontsize=12,pad=15)
ax.legend(frameon=False,fontsize=9,loc='upper right');ax.grid(axis='y',alpha=.15);ax.set_axisbelow(True)
ax=fig.add_subplot(gs[0,1]);bg={'1_Adv_ELS_Aggregate':'#E5C886','2_Adv_B_Enriched_Mild':'#EEE3C9','3_Adv_NonAggregate':'#C7DADB','4_Media':'#D3D3D3','5_Plaque_Intima':'#DDD2E2'}
for zn,d in z.groupby('blind_zone'):ax.scatter(d.x_mm,d.y_mm,s=1,color=bg[zn],alpha=.7,rasterized=True)
d=z[z.cluster==0];ax.scatter(d.x_mm,d.y_mm,s=13,color=palette[0],label='簇 0',linewidths=.25,edgecolors='white')
ax.set_aspect('equal');ax.set_title('B  新候选分布（未确认为 stem-like）',loc='left',fontsize=12,pad=15);ax.set_xlabel('空间坐标 x（mm）');ax.set_ylabel('y（mm）');ax.legend(frameon=False,markerscale=1.2)
ax.text(.5,-.21,'底色：黄＝聚集区；浅黄＝B 富集外膜；\n青＝非聚集外膜；灰＝中膜；紫＝斑块',transform=ax.transAxes,ha='center',va='top',fontsize=8,color='#555555')
ax=fig.add_subplot(gs[1,0]);pos=np.arange(2)
for i,partner in enumerate(['B_cells','IL7_positive_stroma']):
 r=nb[nb.partner==partner].iloc[0]
 ax.bar(i-.18,r.med1,.34,color=palette[0]);ax.bar(i+.18,r.med0,.34,color='#9FA6B2')
 ax.text(i, max(r.med1,r.med0)+9,f'FOV 内置换 P={r.p_centered:.3f}\n四项校正 q={r.BH_q_four_diagnostic_tests:.3f}',ha='center',fontsize=9)
ax.set_xticks(pos,['B 细胞','IL7 检出基质细胞']);ax.set_ylim(0,210);ax.set_ylabel('最近距离中位数（μm）')
ax.set_title('C  新候选的邻域证据仍不足',loc='left',fontsize=12,pad=15)
ax.legend([plt.Rectangle((0,0),1,1,color=palette[0]),plt.Rectangle((0,0),1,1,color='#9FA6B2')],['簇 0（90 个）','其余外膜 CD8（31 个）'],frameon=False,fontsize=9,loc='upper left')
ax=fig.add_subplot(gs[1,1]);ax.axis('off');ax.set_title('D  这一步改变了什么？',loc='left',fontsize=12,pad=15)
lines=[('保留','原早期样区域差异得到精确复算。'),('新增','从全部严格 CD8 入口重聚类，\n没有仅在旧早期样细胞中找目标。'),('未解决','还不能把空间候选与冠脉 C2 等同。'),('下一步','用多供体组织和共定位检测确认身份，\n原主队列 C2 仍可继续作为研究主体。')]
for y,(a,b) in zip([.91,.7,.43,.22],lines):
 ax.text(0,y,a,fontsize=11,fontweight='bold',va='top',color='#346E93');ax.text(.18,y,b,fontsize=11,va='top',linespacing=1.6)
fig.text(.1,.055,'统计：区域 Fisher 检验为单供体细胞级对照，详见源表；邻域 P 为 2,000 次 FOV 内中心化均值差置换，图中柱为距离中位数。',fontsize=8.8,color='#555555')
fig.text(.1,.025,'来源：GSE277441，继承 post-QC 分区与非 T 伙伴定义；COSMX_C2_LUO_20261205_v1。旧图、正式细胞名单及注释保留。',fontsize=8.8,color='#666666')
save(fig,'Fig02_spatial_definition_comparison')
print('Saved two PNG + SVG figures')
