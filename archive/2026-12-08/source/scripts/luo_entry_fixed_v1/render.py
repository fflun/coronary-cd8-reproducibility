from pathlib import Path
import sys,json,os,html
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.lines import Line2D
font_manager.fontManager.addfont('C:/Windows/Fonts/msyh.ttc')
plt.rcParams.update({'font.family':'Microsoft YaHei','font.size':10,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.facecolor':'white'})
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01';T=ROOT/'results/tables/LUO_ENTRY_FIXED_v1';N=R/'remote';P=ROOT/'reports/固定基因空间_CD4CD8入口对照_20261114_v1';F=ROOT/'results/figures/LUO_ENTRY_FIXED_v1';F.mkdir(parents=True,exist_ok=True)
M=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';s=json.loads((R/'assessment.json').read_text());cfg=json.loads((R/'config.json').read_text())
base=pd.read_csv(R/'baseline_members.csv').set_index('barcode');keep=pd.read_csv(R/'MINUS642_members.csv').set_index('barcode');plus=pd.read_csv(R/'PLUS6_members.csv').set_index('barcode')
coords={'BASE':pd.read_csv(M/'remote/MAPPED_umap.csv.gz').set_index('barcode'),'MINUS642':pd.read_csv(N/'MINUS642_umap.csv.gz').set_index('barcode'),'PLUS6':pd.read_csv(N/'PLUS6_umap.csv.gz').set_index('barcode')};coords['BASE_CROP']=coords['BASE'].loc[keep.index]
labs=sorted(base.old_cluster.unique(),key=lambda v:int(v.rsplit('C',1)[1]));palette={v:plt.get_cmap('tab20')(i) for i,v in enumerate(labs)}
def save(fig,n):fig.savefig(F/(n+'.png'),dpi=180,bbox_inches='tight');fig.savefig(F/(n+'.svg'),bbox_inches='tight');plt.close(fig)
fig,axes=plt.subplots(2,2,figsize=(11.6,10.6));titles={'BASE':'BASE：原13,330细胞','BASE_CROP':'BASE_CROP：只隐藏642，不重算','MINUS642':'MINUS642：12,688细胞，独立重跑','PLUS6':'PLUS6：补入既有6候选，再独立重跑'}
for ax,arm in zip(axes.flat,['BASE','BASE_CROP','MINUS642','PLUS6']):
 z=coords[arm];known=z.old_cluster.ne('PRIOR_APPROVED6');zz=z[known];xy=zz.iloc[:,-2:].to_numpy();order=np.random.default_rng(20260827).permutation(len(zz))
 ax.scatter(xy[order,0],xy[order,1],s=1.5,c=[palette[v] for v in zz.old_cluster.iloc[order]],alpha=.65,linewidths=0,rasterized=True)
 for label in labs:
  m=zz.old_cluster.eq(label)
  if m.any():ax.text(*np.median(xy[m],axis=0),label.replace('LUO_V1_',''),ha='center',fontsize=8,bbox=dict(boxstyle='round,pad=.1',fc='white',ec='none',alpha=.65))
 if (~known).any():
  v=z[~known].iloc[:,-2:].to_numpy();ax.scatter(v[:,0],v[:,1],marker='*',s=70,c='#142b40',edgecolors='white',linewidths=.5,zorder=5)
 ax.set_title(titles[arm],fontsize=12);ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2')
axes[0,1].set_xlim(axes[0,0].get_xlim());axes[0,1].set_ylim(axes[0,0].get_ylim())
handles=[Line2D([0],[0],marker='o',ls='',color=palette[v],markersize=5,label=v.replace('LUO_V1_','')) for v in labs]+[Line2D([0],[0],marker='*',ls='',color='#142b40',markersize=8,label='既有6候选')]
fig.suptitle('将隐藏细胞与真正重算上游分开比较',fontsize=16,y=1.02);fig.tight_layout(pad=2);fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,-.06),ncol=7,frameon=False,fontsize=8.5)
fig.text(.07,-.115,'GSE314596，26 sample_batch；固定14,275基因、H30参数与种子。颜色均为旧H30标签，按条码对应。\n上排坐标及范围完全相同；下排独立拟合，未旋转或拉开坐标。星号仅标记既有候选，不表示stem-like。v1/run01',fontsize=9,color='#526477');save(fig,'01_entry_UMAP_four_views')

pa=pd.read_csv(T/'paired_boundary_changes.csv');bs=pd.read_csv(T/'boundary_change_summary.csv');pairnames=['LUO_V1_C1__LUO_V1_C3','LUO_V1_C2__LUO_V1_C5','LUO_V1_C7__LUO_V1_C9'];short=['C1 / C3','C2 / C5','C7 / C9']
fig,axes=plt.subplots(2,2,figsize=(11.7,9.1),sharey=True)
for r,comp in enumerate(['REFIT_AFTER_REMOVAL','TOTAL_REMOVAL_EFFECT']):
 for c,space in enumerate(['pca','harmony']):
  ax=axes[r,c];ax.axhline(0,c='#6d7985',lw=1)
  for j,pair in enumerate(pairnames):
   z=pa[pa.comparison.eq(comp)&pa.space.eq(space)&pa.pair.eq(pair)];v=z.delta_cross.to_numpy()*100
   ax.scatter(j+np.linspace(-.15,.15,len(v)),v,s=20,c=np.where(v<0,'#167d9a',np.where(v>0,'#bd794a','#88949f')),alpha=.8);ax.hlines(np.median(v),j-.23,j+.23,color='#203346',lw=3)
   ax.text(j,1.02,f'n={len(v)}；{np.median(v):+.2f}',transform=ax.get_xaxis_transform(),ha='center',fontsize=9)
  ax.set_xticks(range(3),short);ax.set_title(('同成员重算影响' if r==0 else '移除近邻＋重算总影响')+' · '+('PCA' if space=='pca' else 'Harmony'),pad=30);ax.set_ylabel('跨界比例配对变化（百分点）')
fig.suptitle('暂排642后，没有普遍改善旧状态边界',fontsize=16,y=1.02);fig.tight_layout(pad=2.3)
fig.text(.07,-.04,'同一批12,688保留细胞作为评价对象；每侧≥10细胞、同样本最多20近邻、两旧类别等权。\n负值为跨界减少，正值为增加。每点一个sample_batch，黑线为配对变化中位数。v1/run01',fontsize=9,color='#526477');save(fig,'02_entry_highdim_decomposition')

over=pd.read_csv(T/'same_cell_neighbor_overlap.csv');fig,ax=plt.subplots(figsize=(9.8,4.8));xx=np.arange(2)
for k,space in enumerate(['pca','harmony']):
 vals=[float(over.loc[over.comparison.eq(comp)&over.space.eq(space),'mean_neighbor_overlap'].iloc[0])*100 for comp in ['REFIT_AFTER_REMOVAL','ADD_APPROVED6']]
 bars=ax.bar(xx+(k-.5)*.3,vals,width=.28,color=['#8dc7c7','#167d9a'][k],label=space.upper())
 for bar,val in zip(bars,vals):ax.text(bar.get_x()+bar.get_width()/2,val+1.5,f'{val:.2f}%',ha='center')
ax.set_ylim(0,110);ax.set_ylabel('共同细胞的k20近邻平均重叠（%）');ax.set_xticks(xx,['暂排642后重算','再补入既有6候选']);ax.legend(frameon=False);ax.set_title('本次入口扰动在Harmony后的邻域中变化更大',loc='left',fontsize=14,pad=16)
fig.text(.11,-.07,'同一12,688细胞；前一比较为BASE_CROP→MINUS642，后一为MINUS642→PLUS6共同成员。\n补入6时HVG共有1,999/2,000，PCA邻域约98%重叠；此图不单独证明Harmony错误。v1/run01',fontsize=9,color='#526477');save(fig,'03_entry_sensitivity_by_space')

markers=pd.read_csv(T/'paper_marker_boundary_support.csv');genes=['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','CCL5','LTB','MAL'];fig,axes=plt.subplots(1,2,figsize=(10,6.8),sharey=True)
for ax,arm in zip(axes,['BASE','MINUS642']):
 z=markers[markers.arm.eq(arm)].pivot(index='gene',columns='pair',values='median_delta').reindex(index=genes,columns=pairnames);im=ax.imshow(z,cmap='RdBu_r',vmin=-3,vmax=3,aspect='auto');ax.set_title(arm);ax.set_xticks(range(3),short);ax.set_yticks(range(12),[g+'（补充）' if g in ['LTB','MAL'] else g for g in genes]);ax.axhline(9.5,c='#617588',lw=.8,ls='--')
 for i in range(12):
  for j in range(3):v=z.iloc[i,j];ax.text(j,i,f'{v:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(v)>1.9 else '#203346')
fig.suptitle('记忆与效应程序的样本支持仍然保留',fontsize=15,y=1.02);fig.subplots_adjust(right=.86,wspace=.15,bottom=.15);cax=fig.add_axes([.89,.21,.025,.63]);fig.colorbar(im,cax=cax,extend='both',label='样本内log2(CPM+1)差的中位数')
fig.text(.09,.01,'旧两群以前者减后者；23/25/12个共同可比较sample_batch；颜色在±3截断，数字为原值。\n同一细胞的标准化表达不变；组间变化来自移除成员后的组成。LTB/MAL为项目补充。\nGSE314596 · 描述性样本聚合，非疾病差异P值或stem-like认证。v1/run01',fontsize=9,color='#526477');save(fig,'04_entry_marker_support')

def link(p,label):return f'<a href="{html.escape(os.path.relpath(p,P).replace(os.sep,"/"))}">{html.escape(label)}</a>'
def img(n):return f'<img src="../../results/figures/LUO_ENTRY_FIXED_v1/{n}.png" alt="{n}">'
def table(z):return z.to_html(index=False,border=0,escape=True,float_format=lambda v:f'{v:.3f}')
names={'DIRECT_POOL_REMOVAL':'仅移出近邻池','REFIT_AFTER_REMOVAL':'共同成员重算','TOTAL_REMOVAL_EFFECT':'移除＋重算总影响','ADD_APPROVED6':'再补入6'}
tab=bs.copy();tab['比较']=tab.comparison.map(names);tab['空间']=tab.space.str.upper();tab['边界']=tab.pair.map(dict(zip(pairnames,short)));tab['跨界变化_百分点']=tab.median_delta_cross*100
tab=tab[['比较','空间','边界','samples','跨界变化_百分点','decreased','increased','ties']].rename(columns={'samples':'样本数','decreased':'减少','increased':'增加','ties':'相同'})
refit=tab[tab['比较'].eq('共同成员重算')];additional=tab[tab['比较'].eq('再补入6')]
identity=pd.read_csv(T/'identity_by_arm_sample.csv');ident=identity[identity.sample_batch.eq('ALL')][['arm','cells','RNA_CD8_detected','RNA_CD8_both_undetected','prior_CD8_protein_review']].rename(columns={'arm':'版本','cells':'细胞数','RNA_CD8_detected':'检出CD8A或CD8B','RNA_CD8_both_undetected':'CD8A/B双未检出','prior_CD8_protein_review':'既有严格蛋白复核信号'})
six=pd.read_csv(T/'six_candidate_positions.csv')[['sample_batch','new_cluster']].rename(columns={'sample_batch':'样本','new_cluster':'PLUS6计算簇（仅本版）'})
doc=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>固定基因空间的CD4/CD8入口对照</title><style>
body{{margin:0;font:16px/1.75 "Microsoft YaHei",sans-serif;color:#203346;background:#f0f4f7}}main{{max-width:1170px;margin:auto;background:white;padding:36px 30px 70px}}h1{{font-size:29px;line-height:1.4}}h2{{font-size:23px;border-left:5px solid #167d9a;padding-left:13px;margin-top:38px}}h3{{font-size:18px}}.lead{{padding:20px 25px;background:#eaf5f7;border-radius:9px}}.warn{{padding:16px 22px;background:#fff3e7;border-left:4px solid #bd794a}}.meta,.note{{font-size:14px;color:#596c7f}}a{{color:#086e92;text-decoration:none}}a:hover{{text-decoration:underline}}img{{width:100%;height:auto;margin:18px 0}}table{{width:100%;border-collapse:collapse;margin:20px 0;font-size:13px;line-height:1.65}}th,td{{text-align:left;padding:10px;border-bottom:1px solid #dbe4eb;vertical-align:top}}th{{background:#edf3f7}}.scroll{{overflow-x:auto}}details{{border:1px solid #dbe4eb;padding:16px;margin:18px 0}}summary{{font-weight:bold;cursor:pointer}}@media(max-width:760px){{main{{padding:25px 15px}}}}</style><main>
<div class="meta">2026-11-14 · LUO_ENTRY_FIXED_v1/run01 · 入口敏感性独立对照完成</div>
<h1>暂排CD4偏向候选，并未使三个重点边界普遍变清楚</h1>
<div class="lead"><strong>已验证：</strong>固定14,275基因和H30参数，完成12,688及12,694两个独立上游版本；共同细胞的原始计数及标准化表达完全一致。<br><strong>主要结果：</strong>暂排642后的重算没有普遍改善高维边界；C7/C9在Harmony中跨界反而增加。记忆与效应marker的样本支持仍然保留。<br><strong>新增线索：</strong>只补入6个候选，PCA邻域约98%重叠，Harmony后约72%，分区从12簇变11簇；细分结果对入口扰动敏感，变化主要体现在Harmony之后，尚不能据此判定算法错误。</div>
<p>{link(P/'固定设计与入口名单.md','冻结设计与参数')} · {link(T/'excluded642_evidence.csv','暂排642的逐细胞证据')} · {link(T/'added6_evidence.csv','补入6的既有证据')} · {link(T/'entry_flow_by_sample.csv','逐样本细胞流转')}</p>
<h2>1. 具体改变了哪些入口</h2>
<table><tr><th>版本</th><th>细胞数</th><th>处理</th></tr><tr><td>BASE</td><td>13,330</td><td>复用上轮MAPPED对象，不重复计算</td></tr><tr><td>BASE_CROP</td><td>12,688</td><td>只在BASE坐标隐藏原642个候选，未重新拟合，仅作删点对照</td></tr><tr><td>MINUS642</td><td>12,688</td><td>暂排既有642后，从相同基因计数重新完成HVG/PCA/Harmony/图/聚类/UMAP</td></tr><tr><td>PLUS6</td><td>12,694</td><td>在MINUS642上补入此前获准的6个候选，再完整重算</td></tr></table>
<p>暂排依据复用原名单：ADT总UMI≥50、CD4 CLR≥1.5、CD8A CLR&lt;1；它是既有敏感性规则，不是罗人源论文原始门，也不证明642个全部为确证CD4。主要涉及旧C0 170个、C1 159个、C3 124个，另有C7 18个、C9 17个及其他簇少量成员。其余635个RNA未检出且蛋白未定者仍保留；没有新增阈值、整簇删选或批量恢复其他候选。</p>
{table(ident)}
<p class="note">上表是成员组成核对，不是独立“纯度提升”证明。CD4 RNA全零受旧入口排除规则影响；严格CD8蛋白信号使用旧RNA标签作参照、召回有限，不能把未命中者当CD8阴性。6个候选的原授权不变，但它们不是已确证stem-like。</p>
<h2>2. 直接看删点与真正重跑的差别</h2>
{img('01_entry_UMAP_four_views')}
<p>BASE有11个计算簇，MINUS642有12个，PLUS6有11个。颜色保持旧H30身份标签，仅用于追踪；不将旧C7等同于新版本同编号簇。BASE_CROP与MINUS642共同成员的ARI为<strong>{s['ARI']['BASE_crop_vs_MINUS642']:.3f}</strong>，MINUS642与PLUS6共同成员为<strong>{s['ARI']['MINUS642_vs_PLUS6']:.3f}</strong>。簇数和细分成员发生变化，但这不是新增生物状态已经获得认证。</p>
<p>{link(T/'common12688_cluster_crosswalk.csv.gz','共同12,688个细胞的新旧对应')} · {link(T/'BASE_MINUS642_cluster_crosswalk.csv','BASE与暂排版交叉表')} · {link(T/'MINUS642_PLUS6_cluster_crosswalk.csv','暂排版与补入版交叉表')}</p>
<h2>3. 同一批保留细胞上的高维边界</h2>
<p>所有比较都以同一12,688个保留细胞为评价对象。BASE_ANCHORS沿用原PCA/Harmony坐标、近邻池仍可含642；BASE_CROP将642移出近邻池；MINUS642才重新拟合。这分别量化“移除近邻本身”和“重新学习空间”的影响。每个样本每侧至少10个细胞，最多20个近邻，两个旧类别等权。</p>
{img('02_entry_highdim_decomposition')}
<h3>先看真正重算带来的增量：MINUS642 − BASE_CROP</h3>{table(refit)}
<p>Harmony中C1/C3、C2/C5的变化中位仅−0.069、−0.063个百分点，方向缺乏一致性；C7/C9为<strong>+0.652个百分点</strong>，9/12个样本跨界增加，轮廓系数变化中位−0.0053。PCA中C7/C9反而略减少0.106个百分点。因此不能把“排掉CD4候选”概括成各层边界均改善。</p>
<p>若连同将642移出原近邻池的直接影响，Harmony总跨界变化中位分别为<strong>+0.525、+0.069、+1.674个百分点</strong>。这不意味着应为了图更分开而保留疑似CD4；删除同一旧类别内近邻本就可能使剩余细胞更多连接到另一类别。身份审阅和图的分离程度是两个判断。</p>
<p class="note">C7/C9的可比较样本由原15个变为12个：sample25、sample44、WashU2的C9由各10个降至9、8、9，未达到冻结的每侧10细胞要求；所有本轮配对比较使用相同12个样本，未择优删样本。各阶段的中位数不能相加；逐样本的直接影响＋重算影响才等于总影响。</p>
<details><summary>全部分解结果与补入6的效果</summary>{table(tab)}<p>负值表示跨旧边界比例减少，正值表示增加。小于1×10⁻¹²的算术残差仅在方向统计中视为零，原始差值保留；这不是新的生物学效应阈值。</p></details>
<p>{link(T/'boundary_by_sample.csv','各阶段原始边界指标')} · {link(T/'paired_boundary_changes.csv','逐样本配对变化')} · {link(T/'boundary_sample_eligibility.csv','样本数与可评价条件')} · {link(T/'same_cells_highdim_metrics.csv','共同细胞整体邻域指标')}</p>
<h2>4. 哪一层对微小入口变化更敏感</h2>
{img('03_entry_sensitivity_by_space')}
<p>暂排642后，HVG仍共享1,947/2,000，PCA邻域重叠<strong>86.70%</strong>、Harmony为<strong>67.98%</strong>。再补入6时，HVG共享1,999/2,000，PCA邻域重叠<strong>97.94%</strong>、Harmony为<strong>71.52%</strong>。这次扰动在Harmony后的邻域中变化更大，随后Louvain分区也变化；细簇标签不能仅靠一次分区固定。</p>
<div class="warn">这定位了本次扰动在哪一层放大，尚未证明Harmony“过度校正”或输入数据有问题。成员变化也会改变拟合与初始化；本轮未固定PCA矩阵单独重试Harmony，也未做多随机种子稳定性实验，因此不能把软件某一参数定为唯一原因。</div>
<p>补入6后的Harmony变化中位：C1/C3 +0.074、C2/C5 −0.204、C7/C9 −0.557个百分点；并未获得三个边界一致改善。6个候选分布在PLUS6的多个计算簇，不能将其中某个新簇直接命名为干细胞样：</p>{table(six)}
<p>{link(T/'HVG_entry_effects.csv','HVG变化')} · {link(T/'same_cell_neighbor_overlap.csv','分空间邻域重叠')} · {link(T/'six_candidate_positions.csv','6个候选定位')}</p>
<h2>5. 相邻但有可重复marker差异</h2>
{img('04_entry_marker_support')}
<p>在共同可比较的12个样本中，C7相对C9的CCR7、LEF1、SELL方向均为12/12一致，TCF7为11/12；C9的GZMK、NKG7、CCL5为12/12偏高。暂排642后，这些方向仍保留。TCF7样本内log2(CPM+1)差的中位数约由0.919变为1.100；这反映旧群成员组成变化，不是保留细胞自己产生了新的表达。</p>
<p>每个共同细胞在相同基因空间下的原始计数和LogNormalize结果均保持一致，已核完整稀疏矩阵哈希。PLUS6没有改变共同成员的表达；新的分区不能被解释为这些细胞的转录组被修改。新计算簇的逐样本marker证据另外保留，正式注释仍不变。</p>
<p>罗论文人颈动脉的TCF7/CCR7/SELL/CD44、人PVAT的补充证据、小鼠naïve对照继续分别解释；LTB/MAL是项目补充，LEF1不能冒充统一人源入口。C7仍有naïve/早期记忆替代解释，TCF7高不认证stem-like/Tpex；C9偏效应程序也不自动等于论文对应状态。</p>
<p>{link(T/'paper_marker_boundary_support.csv','marker样本支持汇总')} · {link(T/'paper_marker_by_sample.csv','每个样本的表达和检出率')} · {link(T/'new_cluster_sample_marker_evidence.csv.gz','两个新版本每簇×样本的marker证据')} · {link(ROOT/'reports/基因ID与父TNK_CD4CD8边界核查_20261114_v1/论文定义与裁决边界.md','论文原文、代码位置与状态定义')}</p>
<h2>6. 本轮能回答什么</h2>
<ul><li><strong>已验证：</strong>在固定本次基因空间及参数后，这642个CD4偏向候选的暂排，没有使重点边界普遍分开；补入6个候选也没有一致改善。单纯这两项入口变化不足以解释或解决整体紧密。</li><li><strong>已验证：</strong>记忆与效应程序的样本支持仍存在，图上相邻不等于没有表达差异；细簇数量和成员对入口扰动敏感，主要变化体现在Harmony后的邻域/分区。</li><li><strong>尚不能确定：</strong>其余未决身份、深度/污染、真实连续状态与整合优化各自贡献多少；不能把本轮主来源结果推广成五来源全图的最终裁决。</li></ul>
<p><strong>建议下一步进行什么：</strong>将跨样本稳定的记忆/效应程序作为主要状态证据；如继续定位细簇不稳定，固定PCA输入与细胞名单，单独检查Harmony和图聚类的稳定性。该下一阶段尚未运行，不能靠继续增删细胞追求空隙。</p>
<h2>7. 执行与完整性</h2>
<p>实际服务器合成完整链预检PASS后读取研究对象。输入准备核对新增6的486个RNA值、条码和sample_batch，源对象与上轮MAPPED前后SHA一致。两个新分支并行，各4CPU/32GiB、UMAP单线程，预检、输入提取和正式拟合均exit0；BASE不重复计算。R4.5.3、Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12及H30函数、种子20260827不变。</p>
<p>固定14,275行及顺序；LogNormalize10000、vst2000HVG、PCA30、sample_batch Harmony(theta2/lambda1/sigma0.1)、k20/SNN、Louvain0.6、UMAP cosine/30邻居/min.dist0.3/500轮。HVG按同一规则重选是入口改变的后果，没有强制保留旧HVG。26,975项固定群marker聚合独立核对通过。结果为描述性样本比较，不是疾病DE统计；sample_batch未全部认证为独立供体。</p>
<p>所有新结果进入独立目录；正式名单、注释、旧对象与旧图保留。此次是项目H30入口敏感性适配，不是罗作者完整人源流程复刻。</p>
<p>{link(R/'delivery_QA.json','交付核验回执')} · {link(R/'delivery_manifest.json','文件SHA清单')} · {link(R/'remote_manifest.json','48个远端文件核验')} · {link(R/'remote/preflight.json','真实环境预检')} · {link(R/'remote/extract_done.json','输入一致性')} · {link(R/'remote/complete.json','计算完成回执')} · {link(R/'assessment.json','定量结论原值')} · {link(R/'roundoff_review.json','数值零值方向复核')} · {link(R/'config.json','完整配置')}</p>
</main></html>'''
(P/'00_固定基因空间入口对照.html').write_text(doc,encoding='utf-8')
(P/'结果解释.txt').write_text('已完成固定14275基因与H30参数的入口对照：BASE13330、暂排642后12688、再补既有6后12694。共有细胞counts及标准化表达完全一致，正式结果不变。\n\n暂排后的重算相对同成员BASE_CROP，Harmony跨界比例配对变化中位C1/C3 −0.069、C2/C5 −0.063、C7/C9 +0.652百分点；连同移出近邻池的总影响分别+0.525、+0.069、+1.674。没有普遍改善。C7/C9的记忆与效应marker支持仍保留。\n\n补入6时HVG共享1999/2000，PCA近邻97.94%重叠、Harmony71.52%，簇数12变11。提示细分区对入口扰动敏感，变化在Harmony后更大；不能据此判定过度校正或数据失效。\n\n建议下一步固定PCA输入与细胞名单，单独检查Harmony及图聚类稳定性；以跨样本主要状态作为注释依据。本轮未启动下一阶段。\n',encoding='utf-8')
print('Rendered four PNG/SVG figures and the independent report.')
