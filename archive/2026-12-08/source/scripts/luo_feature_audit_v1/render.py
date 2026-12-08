"""Source-backed figures/report; no changes to embedding or scientific labels."""
from pathlib import Path
import sys,json,html,os,hashlib,re
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from matplotlib import font_manager
font=Path('C:/Windows/Fonts/msyh.ttc')
if font.exists():font_manager.fontManager.addfont(str(font));plt.rcParams['font.family']=font_manager.FontProperties(fname=str(font)).get_name()
plt.rcParams.update({'axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
R=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01';E=R/'collected_final';T=ROOT/'results/tables/LUO_FEATURE_SPACE_AUDIT_v1'
F=ROOT/'results/figures/LUO_FEATURE_SPACE_AUDIT_v1';F.mkdir(parents=True,exist_ok=True)
P=ROOT/'reports/原图主来源共有基因与全流程核查_20261114_v1';P.mkdir(parents=True,exist_ok=True)
sm=json.loads((R/'assessment_complete.json').read_text());sup=json.loads((R/'supplement_complete.json').read_text())
md=pd.read_csv(E/'fixed_cell_context.csv.gz').set_index('barcode')
emb={a:pd.read_csv(E/(a+'_umap.csv.gz')).set_index('barcode').loc[md.index] for a in ['COMMON','FULL']}
old=pd.read_csv(ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/new_umap_coordinates.csv').set_index('barcode').loc[md.index]
labs=sorted(md.old_cluster.unique(),key=lambda x:int(x.rsplit('C',1)[1]));color={x:plt.get_cmap('tab20')(i) for i,x in enumerate(labs)}
order=np.random.default_rng(20260827).permutation(len(md))
def short(x):return x.replace('LUO_V1_','')
def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight',facecolor='white');fig.savefig(F/(name+'.pdf'),bbox_inches='tight',facecolor='white');plt.close(fig)
def scatter(ax,x,y,labels,colors,title):
 ax.scatter(np.asarray(x)[order],np.asarray(y)[order],c=[colors[z] for z in np.asarray(labels)[order]],s=2.3,alpha=.72,linewidths=0,rasterized=True)
 ax.set_title(title,fontsize=11);ax.set_aspect('equal',adjustable='datalim');ax.set_xlabel('UMAP 1');ax.set_ylabel('UMAP 2');ax.set_xticks([]);ax.set_yticks([])
fig,axs=plt.subplots(1,3,figsize=(15,5.5))
scatter(axs[0],old.UMAP1,old.UMAP2,md.old_cluster,color,'旧 H30：五来源拟合的坐标\n只显示其中主来源 13,330 细胞')
for ax,a,n in zip(axs[1:],['COMMON','FULL'],[13777,33538]):scatter(ax,emb[a].LUOUMAP_1,emb[a].LUOUMAP_2,md.old_cluster,color,f'{a}：主来源独立重算\n{n:,} 基因；相同 13,330 细胞')
fig.legend([Line2D([0],[0],marker='o',lw=0,color=color[l],markersize=5) for l in labs],[short(l) for l in labs],loc='lower center',ncol=13,frameon=False,bbox_to_anchor=(.5,.025))
fig.suptitle('同一批细胞、同一套旧 H30 颜色；图中空隙不作为成功标准',fontsize=15,y=1.02)
fig.text(.5,-.015,'GSE314596 · 26 sample_batch · 新两版均 H30 / seed 20260827 / UMAP 30邻居、min.dist 0.3、500轮；各图坐标独立拟合，轴尺度不可直接比较',ha='center',fontsize=9)
fig.subplots_adjust(bottom=.18,wspace=.22);save(fig,'01_同细胞基因空间UMAP')
fig,axs=plt.subplots(1,2,figsize=(12,5.4))
for ax,a,prefix in zip(axs,['COMMON','FULL'],['K','F']):
 u=emb[a];levels=sorted(u.new_cluster.unique(),key=lambda x:int(x.rsplit('C',1)[1]));cc={x:plt.get_cmap('tab20')(i) for i,x in enumerate(levels)}
 scatter(ax,u.LUOUMAP_1,u.LUOUMAP_2,u.new_cluster,cc,a+'：11 个新计算簇')
 for lab,z in u.groupby('new_cluster'):
  ax.text(z.LUOUMAP_1.median(),z.LUOUMAP_2.median(),prefix+lab.rsplit('C',1)[1],fontsize=9,ha='center',bbox=dict(facecolor='white',alpha=.75,pad=1,edgecolor='none'))
fig.suptitle('新簇仅按细胞对应表连接：K 与 F 的同号不代表同群',fontsize=14)
fig.text(.5,.01,'GSE314596 · 同一 13,330 细胞 / 26 sample_batch · 正式注释未替换；新簇样本构成及旧新对应见数据表',ha='center',fontsize=9)
fig.subplots_adjust(bottom=.14,top=.86);save(fig,'02_独立新簇')
p=pd.read_csv(T/'paired_boundary_changes.csv');pairs=list(p.pair.unique())
fig,axs=plt.subplots(1,3,figsize=(14,8.5))
for ax,pair in zip(axs,pairs):
 z=p[p.pair==pair];samples=sorted(z.sample_batch.unique(),key=lambda s: (not 'sample' in s,int(s.rsplit('sample',1)[1]) if 'sample' in s else s))
 for sp,off,c in [('pca',-.13,'#d97a53'),('harmony',.13,'#187e88')]:
  v=z[z.space==sp].set_index('sample_batch').loc[samples];ax.scatter(v.delta_cross_FULL_minus_COMMON*100,np.arange(len(samples))+off,c=c,s=24,label='PCA 30' if sp=='pca' else 'Harmony 30')
 ax.axvline(0,c='#8b96a3',lw=1);ax.set_yticks(range(len(samples)),[s.replace('GSE314596_','') for s in samples]);ax.invert_yaxis();ax.grid(axis='x',alpha=.18);ax.set_title(pair.replace('LUO_V1_','').replace('__',' / ')+f' · {len(samples)} 样本')
 ax.set_xlabel('FULL − COMMON 跨界邻居比例\n百分点；负值 = 旧边界更清楚')
for ax in axs:ax.set_xlim(-4.3,6.0)
fig.legend(*axs[0].get_legend_handles_labels(),frameon=False,loc='upper center',bbox_to_anchor=(.5,.965),ncol=2);fig.suptitle('逐样本结果：补回基因没有让三个旧边界普遍改善',fontsize=15,y=1.01)
fig.text(.5,-.015,'固定旧 H30 成员；每样本每侧 ≥10细胞；两侧等权 k20；样本不是已认证独立供体。旧标签是内部参照，不是真值。',ha='center',fontsize=9)
fig.tight_layout(rect=(0,0,1,.93));save(fig,'03_逐样本边界变化')
panel=pd.read_csv(T/'paper_panel_boundary_support.csv')
genes=['TCF7','CCR7','SELL','CD44','LEF1','MAL','GZMK','GZMB','NKG7','CCL5','PRF1','IFNG','ID3','CD8A','CD8B','PDCD1','TOX','SLAMF6']
hm=panel.pivot(index='gene',columns='pair',values='median_delta_full').loc[genes,pairs]
ag=panel.pivot(index='gene',columns='pair',values='direction_agreement_full').loc[genes,pairs]
fig,ax=plt.subplots(figsize=(8.5,8.2));im=ax.imshow(hm.to_numpy(),cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-3,vcenter=0,vmax=3),aspect='auto')
for i,g in enumerate(genes):
 for j,pa in enumerate(pairs):
  d=hm.loc[g,pa];v=ag.loc[g,pa];ax.text(j,i,f'{d:+.2f} / {v:.0%}',ha='center',va='center',fontsize=9,color='white' if abs(d)>1.6 else '#1e293b')
ax.set_yticks(range(len(genes)),genes);ax.set_xticks(range(3),[x.replace('LUO_V1_','').replace('__',' − ') for x in pairs]);ax.set_title('相同旧成员的样本内表达差异\n数值：中位 log2(CPM+1)差 / 非零同向样本比例',pad=15)
fig.colorbar(im,ax=ax,pad=.03,label='第一簇 − 第二簇；色条截于 ±3，数值不截断')
fig.text(.5,.015,'GSE314596 · 23 / 25 / 15 个合格样本 · 完整基因总 UMI 归一化；无疾病检验 P 值\n论文核心、naïve参照与补充基因按来源表分组；不是全部来自同一论文部分，也不是细胞选入阈值',ha='center',fontsize=9)
fig.subplots_adjust(bottom=.13,left=.14,right=.85,top=.87);save(fig,'04_marker样本支持')
loss=pd.read_csv(T/'gene_loss_by_sample.csv').sort_values('median_lost_UMI')
fig,axs=plt.subplots(1,2,figsize=(13,7),gridspec_kw={'width_ratios':[1,1.6]})
axs[0].bar(['主来源\nRNA行','大类四来源\n交集','T层再加入\nGSE184073'],[33538,15993,13777],color=['#187e88','#67a9ad','#abc9ca'])
for i,n in enumerate([33538,15993,13777]):axs[0].text(i,n+700,f'{n:,}',ha='center')
axs[0].set_ylim(0,38000);axs[0].set_ylabel('可用基因行数（包括本批细胞未检出行）');axs[0].set_title('限制实际发生在上游两次取交集')
axs[1].barh(loss.sample_batch.str.replace('GSE314596_','',regex=False),100*loss.median_lost_UMI,color='#187e88');axs[1].axvline(100*sm['extract']['median_lost_UMI'],c='#d97a53',ls='--',label='全体细胞中位 2.88%');axs[1].legend(frameon=False);axs[1].set_xlabel('每样本内：每细胞丢失 UMI 比例的中位数（%）');axs[1].set_title('丢失的计数比例不等于信息价值')
fig.suptitle('19,761 行被排除，其中 9,001 行在固定 13,330 细胞中检出',fontsize=14,y=1.01);fig.tight_layout();save(fig,'05_基因与计数损失')

def rel(path):return Path(os.path.relpath(path,P)).as_posix()
def link(path,label):return f'<a href="{html.escape(rel(path),quote=True)}">{html.escape(label)}</a>'
def figure(name,caption):return f'<figure><a href="{rel(F/(name+".png"))}"><img src="{rel(F/(name+".png"))}" alt="{html.escape(caption)}"></a><figcaption>{caption} · {link(F/(name+".pdf"),"下载 PDF")}</figcaption></figure>'
def table(data):return '<div class="scroll">'+data.to_html(index=False,escape=False,border=0)+'</div>'
bs=pd.read_csv(T/'boundary_change_summary.csv');out=[]
for pair,z in bs.groupby('pair',sort=False):
 h=z[z.space=='harmony'].iloc[0];pc=z[z.space=='pca'].iloc[0]
 out.append({'固定旧边界':pair.replace('LUO_V1_','').replace('__',' / '),'可比较样本':int(h.samples),'Harmony变化（百分点）':f'{h.median_paired_cross_delta*100:+.2f}','改善样本':f'{int(h.samples_cross_decreased)}/{int(h.samples)}','PCA变化（百分点）':f'{pc.median_paired_cross_delta*100:+.2f}'})
tab=table(pd.DataFrame(out))
aliases=pd.read_csv(T/'verified_symbol_alias_examples.csv');at=aliases[['source_symbol','other_source_symbol','total_UMI','detected_cells']].copy();at.columns=['主来源名称','GSE131778名称','主来源固定细胞UMI','检出细胞']
at['官方同义名证据']=[f'<a href="{x}">官方记录</a>' for x in aliases.official_url]
qc=pd.read_csv(T/'sample_boundary_QC.csv');qrows=[]
for pair,z in qc.groupby('pair',sort=False):
 qrows.append({'边界（前者−后者）':pair.replace('LUO_V1_','').replace('__',' / '),'UMI中位比值的log2':f'{z[z.metric=="total_UMI_full"].log2_ratio.median():+.3f}','检出基因数中位比值的log2':f'{z[z.metric=="nFeature_full"].log2_ratio.median():+.3f}','线粒体比例差（百分点）':f'{z[z.metric=="percent_mt_full"].delta.median():+.3f}'})
methods=pd.DataFrame([
 ['基因空间','先四来源取交集，T层再取一次','GSE155512脚本直接merge三样本，没有这两次显式交集','明确不同'],
 ['QC','主来源300–8000基因、mt<20%，继承已处理作者对象','通用文字≥500基因、mt<10%；155512代码nFeature>200，mito名单计算后未应用','明确不同'],
 ['T/CD8入口','旧线先T，再多marker按簇与逐细胞选CD8；另有父TNK对照','小鼠T/NK；人颈动脉写提取CD8A相关亚群，完整逐细胞规则缺失','必要适配／作者未交代'],
 ['HVG/PCA/图维度','当前H30：2000/30/Harmony30','鼠TNK：3000/50/25；155512：1500/50/Harmony10图','明确不同'],
 ['UMAP输入','当前两版均Harmony30','155512代码省略reduction，实测PCA10；鼠TNK明确Harmony25','明确不同'],
 ['CD8坐标','我们的CD8子层重新计算上游与UMAP','鼠CD8脚本有继承TNK坐标及手工坐标门；人3.11/3.18描述重聚类','明确不同'],
 ['计算簇与生物状态','旧H30 13簇，当前两个主来源对照各11簇，未替换注释','PVAT 5计算簇归3状态；不能要求每个计算簇成为孤岛','必要适配'],
 ['TCF7高群','记忆相关证据与naïve/效应/耗竭证据分别核对','3.11为TCF7/CCR7/SELL/CD44；3.12报告未见明显TCF7记忆群；鼠naïve与Tcf7hi不可混同','必要适配'],
 ],columns=['环节','本项目','罗论文／作者代码','标签'])
lostsupport=sm['lost_supported_genes_by_pair']
state='''<ul><li><b>C1/C3：</b>均为GZMK相关主体，核心记忆/细胞毒面板多数差异小或跨样本不一致；SLAMF6及若干补回基因有方向支持，不能说完全相同。COMMON与FULL分别有约80%/80%、80%/85%的两簇成员进入同一个新簇。更适合先作为同一宽状态下的候选细分，而不是强求两座岛。</li>
<li><b>C2/C5：</b>恢复完整基因后高维边界有小幅改善；IFNG、ID2/ID3、XCL1等差异可跨样本重复。支持保留细分比较，但尚不支持两种独立谱系或明确分化阶段，需控制深度与身份混杂。</li>
<li><b>C7/C9：</b>C7的TCF7较高有13/15样本支持，CCR7/SELL/LEF1较高均有15/15支持；C9的GZMK/NKG7/CCL5等更高。应保留记忆相关与效应相关的差别。C7同时MAL等naïve参照高，且CD44相对C9更低，不能只凭TCF7或图形命名为stem-like/Tpex；需要CD8蛋白身份、naïve对照及相应功能/耗竭证据。</li></ul>'''
summary='''已发现真实的上游信息损失和基因名称对齐缺口，但在同一批主来源细胞中补回完整基因后，三个重点旧边界没有普遍变清楚；当前更支持“不同边界的生物程序、细胞身份与技术因素需分别处理”，尚不能确定原图紧密的单一主因，也不能据此认定数据集坏了或已经证明连续分化。'''
body=f'''<header><div class="eyebrow">LUO_FEATURE_SPACE_AUDIT_v1 / run01 · 2026-11-14 · 独立适配对照</div><h1>共有基因损失，能解释原图挤在一起吗？</h1><p class="lead">{summary}</p><div class="tags"><span>13,330 个固定细胞</span><span>26 个 sample_batch</span><span>COMMON / FULL 两次上游重算</span><span>旧结果与正式注释保留</span></div></header>
<main><section><h2>这次确实做了什么</h2><p>从原16,323个CD8名单中取主来源GSE314596的13,330个细胞，回到源RNA counts；共有基因计数与旧H30对象逐项一致。使用完全相同的H30函数、参数和随机种子，分别从13,777共有基因及源对象33,538基因重新标准化、选高变基因、PCA、Harmony、SNN聚类与UMAP。没有扫描UMAP参数。</p><p>两版均11个新计算簇，分区ARI={sm['ARI_COMMON_FULL']:.3f}；各2,000个高变基因中共有{sm['HVG_shared']:,}个，FULL新增{sm['FULL_HVG_outside_common']}个原交集之外的高变基因。故交集损失并非完全无影响。FULL与COMMON同时改变候选基因及标准化分母，本实验只判定它们的组合效果。</p>{figure('01_同细胞基因空间UMAP','左图与中图同时改变了来源范围，不能单独归因于基因；只有中、右两图是本次同细胞、同参数的基因空间对照。颜色统一为旧H30标签。')}
<p>{link(P/'设计与范围.md','预先记录的设计与限制')} · {link(T/'marker_source_and_coverage.csv','分部marker来源与覆盖表')} · {link(R/'assessment_complete.json','数值结果')}</p></section>
<section><h2>上游明确发现：两次交集与新旧基因名称不一致</h2><div class="flow">源RNA 33,538基因 → 四来源大类交集15,993 → T层再次交集13,777 → CD8继承此基因空间</div><p>排除19,761行，其中9,001行在固定细胞中实际检出。每细胞丢失UMI比例中位数2.88%；但补回的基因占FULL高变基因的31.55%，不能把“计数比例小”直接解释成“信息无关”。</p>{figure('05_基因与计数损失','两次限制可从现存父对象精确恢复；基因行数、检出基因及UMI计数是三个不同量。')}
<p>确认至少以下三例：不同队列有同一基因的官方同义名称，直接按字符串取交集把它们当作不共有。这是需要处理的上游对齐问题。尚未审计全部19,761行的稳定基因ID，也未自动重命名或合并重复计数。</p>{table(at)}
<p><b>核心marker没有被删：</b>TCF7、LEF1、CCR7、SELL、IL7R均存在于两版，并进入两版高变基因；CD44也保留，但不是两版高变基因。TRAV1-2、DCN、LUM不在交集中。TRAV1-2在完整基因空间也仅22/13,330细胞检出，三个重点边界不支持它是主体挤在一起的主要解释；在父T/NK入口仍不能忽略它的覆盖缺失。</p></section>
<section><h2>按样本检查：没有出现三个边界的普遍改善</h2><p>每个样本两侧各≥10细胞，计算30维空间的k20跨界邻居比例，两侧等权。表中为<b>每样本FULL−COMMON差值的中位数</b>，负值表示旧边界更清楚；不是两列总体中位数相减。每样本的近邻搜索限制于该样本，但PCA/Harmony仍由全部26样本共同拟合，并非逐样本独立训练。旧标签来自交集空间，存在有利于COMMON的内部参照偏倚，不能把FULL混合增加直接称为生物学变差。</p>{tab}
<p>C1/C3在Harmony下23/23没有改善；C2/C5在20/25样本改善，但中位仅0.68个百分点；C7/C9仅5/15改善。PCA中方向也类似，故这次结果不支持“全由Harmony压在一起”或“全由共有基因缺失造成”。</p>{figure('03_逐样本边界变化','每个点是一个样本内的两版本差值；PCA与Harmony均检查，不用二维空隙代替高维验证。')}
<p>{link(T/'sample_boundary_eligibility.csv','全部26样本的可评估与不足原因')} · {link(T/'boundary_by_sample.csv','逐样本跨界比例及轮廓系数')} · {link(T/'paired_boundary_changes.csv','逐样本配对差值')}</p></section>
<section><h2>表达差异仍在，不能说“图连着就没有结果”</h2>{state}{figure('04_marker样本支持','正值表示前一簇表达更高，比例为严格同方向的样本占比，零差不计为支持。该表是样本聚合描述，不是独立供体统计检验。')}
<p>丢失基因中，C1/C3、C2/C5、C7/C9分别有19、17、38个符合本轮描述性支持线：至少3个样本、绝对中位差≥0.5、同向≥75%、至少一侧检出≥10%。这些不是经多重检验认证的新marker，也不自动构成独立状态。</p>
<p>{link(T/'paper_panel_per_sample.csv','逐样本marker值')} · {link(T/'paper_panel_boundary_support.csv','面板支持和不支持证据')} · {link(T/'lost_genes_with_sample_support.csv','补回基因的描述性支持')}</p></section>
<section><h2>样本、QC及Harmony：哪些已核实，哪些仍不能排除</h2><p>源metadata中的线粒体比例与完整计数重算最大绝对差{float(sup['source_mt_max_abs_error']):.2g}个百分点；这一主来源没有发现“线粒体字段全零、从而绕过过滤”的实际错误。共有基因counts与源计数完全一致，未发现将标准化值当作raw counts的证据。现有各样本细胞仍有深度差异，以下只是伴随关系，未进行深度匹配的因果实验。</p>{table(pd.DataFrame(qrows))}
<p>前10维中与总UMI的最大绝对Spearman相关，每样本中位数约0.48–0.52，说明深度贡献尚不能排除，也不能仅凭相关决定回归掉这些成分。Harmony使同一样本近邻比例由约56–57%降至7.8%，说明样本结构明显改变，不等于批次被完全消除，也不证明生物信号全部保留。</p>
<p>FULL的11个新簇均覆盖21–26个sample_batch，任一新簇的最大单样本占比不超过19.4%；没有发现新簇由单一样本占多数的情形。这不等于已经排除供体、来源或技术结构，sample_batch也不是已认证独立供体。</p><p>本轮固定原CD8入口，不能解决其余身份问题：旧入口中CD8A/B未检出的T身份救援、CD4蛋白优势候选、MAIT/γδ/NK边界仍需用父T/NK及蛋白证据复核。此前Scrublet低分传播缺失已修复，不能继续当作当前算法漏跑；双细胞方法及环境RNA没有在全部来源统一复验。</p>{figure('02_独立新簇','两版均11簇；图中的K/F是展示前缀，计算输出原簇号由对应表连接，不能跨版本同号认群。')}
<p>{link(T/'new_cluster_sample_support.csv','每个新簇的样本数、最大样本比例与有效样本数')} · {link(T/'COMMON_old_new_mapping.csv','COMMON旧新对应')} · {link(T/'FULL_old_new_mapping.csv','FULL旧新对应')} · {link(T/'sample_boundary_QC.csv','逐样本QC伴随差异')}</p></section>
<section><h2>与罗论文并不完全相同：逐部分核对</h2><p>本项目主来源为人冠脉，组织层面最接近图3.12；图3.11是三个人颈动脉队列整合，图3.18是人PVAT，小鼠又是独立实验。它们不能拼接成“作者完整原流程”。3.11原图主体本来也相连，3.18把5个计算簇归为3种状态，并不要求每个簇隔出明显空隙。</p>{table(methods)}
<p>{link(P/'方法与问题逐项核查.md','完整逐项对照：证据位置、已修复问题和缺失参数')} · {link(ROOT/'references/403007220014_罗仁飞_学位论文.pdf','罗论文原PDF')} · {link(ROOT/'reports/原始UMAP代码与论文原图复核_20261114_v1/00_原图原因核查.html','原图与论文原图视觉核查')}</p>
<p><b>已确认的历史问题：</b>旧CD8脚本单图名把NN叫作SNN，会改变聚类分区；但原UMAP在邻居图之前从Harmony生成，因此不能解释成“这个名字错误导致整个UMAP圆形”。本次两版使用明确双图名及真正SNN。罗155512代码的聚类输入为Harmony、UMAP默认输入为PCA，作者代码自身也需要逐项区分。</p></section>
<section><h2>结论、未决项与下一步</h2><p class="callout">{summary}</p><p><b>已验证：</b>两次基因交集、至少三例同义名称缺口、9,001个有表达的丢失行、631个FULL新增高变基因，以及三个边界恢复后未普遍改善；C7/C9多marker差异有跨样本支持。</p><p><b>待验证：</b>全部基因稳定ID与重复行处理；父级CD8身份和污染贡献；深度与状态差异的相对作用；独立供体及跨队列重复；人源作者完整子层代码和最终对象。现有结果不能证明整套数据有问题，也不能认证stem-like/Tpex或确定连续分化。</p><p><b>建议下一步：</b>先做五来源稳定基因ID/同义名的一对一映射与冲突清单，不直接按名称替换；并沿用父T/NK与蛋白证据解决CD4/CD8边界。C1/C3先用同一宽状态表达，C2/C5保留候选细分，C7/C9保留记忆/效应差异；这是注释建议，正式注释未改。没有自动启动新一轮扫描或新队列。</p></section>
<section><h2>可复现回执与范围</h2><p>实际环境R4.5.3 / Seurat5.6.0 / Harmony2.0.5 / umap-learn0.5.12。300个合成细胞完成两分支完整链后才读取研究对象；源对象和旧H30对象哈希前后相同，44个收取文件SHA验证通过，原计数保全。4CPU/96GiB顺序提取；两拟合各4CPU、24/32GiB并行，总8CPU/56GiB；UMAP每版1线程。</p><p>技术修复：合成基因下划线触发Seurat名称转换，预检捕获并改为兼容名称后通过；样本差异方向统计修正为“零差不计负向支持”。失败/初稿证据及修复日志均保留，科学门槛、真实细胞名单及上游拟合未因该统计修复重跑。</p><p><b>复现声明：</b>本次是本项目H30方法的独立基因空间适配对照，不是作者原数据复现，也不是完整人源作者流程复刻。全流程审查是对现有输入、脚本、回执及原论文的定向核查，不代表全项目所有疾病统计与原始FASTQ已经重新验证。</p><p>{link(R/'collected_final/preflight.json','环境预检')} · {link(R/'aggregation_QA.json','跨语言聚合核对')} · {link(R/'supplement_complete.json','补充核查回执')} · {link(R/'delivery_QA.json','交付验收')} · {link(T,'全部表格')} · {link(F,'全部PNG/PDF')}</p></section></main><footer>独立结果 · 不覆盖正式名单、注释、旧对象或旧图 · 统计单位为sample_batch，未自动认定为独立患者</footer>'''
css='''body{margin:0;background:#f4f6f8;color:#263340;font:16px/1.75 "Microsoft YaHei",sans-serif}header,main,footer{max-width:1240px;margin:auto}header{padding:45px 30px 24px}h1{font-size:34px;line-height:1.3;margin:12px 0}h2{font-size:23px;color:#164d55;margin-top:0}.eyebrow{color:#627784;font-size:13px;letter-spacing:1px}.lead{font-size:19px}.tags{display:flex;gap:10px;flex-wrap:wrap}.tags span{background:#dfecee;border-radius:20px;padding:3px 14px;font-size:13px}main{padding:0 24px}section{background:white;border:1px solid #e2e7eb;border-radius:12px;padding:28px;margin:18px 0}a{color:#147b87}figure{margin:26px 0}img{width:100%;height:auto}figcaption{font-size:13px;color:#60717e;margin-top:8px}.scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:14px}td,th{border-bottom:1px solid #e3e9ec;padding:10px 12px;vertical-align:top;text-align:left}th{background:#edf4f5;white-space:nowrap}li{margin:12px 0}.flow,.callout{background:#eaf4f3;border-left:4px solid #268b89;padding:15px 18px}.flow{text-align:center;font-weight:600}footer{padding:20px 35px 55px;color:#6d7b86;font-size:13px}@media(max-width:700px){header{padding:25px 20px}main{padding:0 10px}section{padding:20px 15px}h1{font-size:28px}body{font-size:15px}}'''
(P/'00_共有基因与全流程核查.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>共有基因与全流程核查</title><style>'+css+'</style>'+body+'</html>',encoding='utf-8')
(P/'结论.md').write_text('# 主来源共有基因实验结论\n\n'+summary+'\n\n'+pd.DataFrame(out).to_csv(index=False)+'\n\n本轮固定GSE314596 13,330细胞、26 sample_batch。C1/C3适合先归同一宽状态，C2/C5保留候选细分，C7/C9保留记忆与效应差别；均非正式注释更新。\n\n详见同目录HTML及方法逐项核查。\n',encoding='utf-8')
print('Rendered 5 PNG + 5 PDF and source-backed HTML report.')
