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
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none','savefig.facecolor':'white'})
R=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';T=ROOT/'results/tables/LUO_MAPPING_FIXED_v1';P=ROOT/'reports/基因映射审定与固定细胞对照_20261114_v1';F=ROOT/'results/figures/LUO_MAPPING_FIXED_v1';F.mkdir(parents=True,exist_ok=True)
E=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01/collected_final'
s=json.loads((R/'assessment.json').read_text());ad=json.loads((R/'adjudication.json').read_text());mq=json.loads((R/'mapping_independent_QA.json').read_text())
md=pd.read_csv(E/'fixed_cell_context.csv.gz').set_index('barcode')
coords={'COMMON':pd.read_csv(E/'COMMON_umap.csv.gz').set_index('barcode').loc[md.index],'MAPPED':pd.read_csv(R/'remote/MAPPED_umap.csv.gz').set_index('barcode').loc[md.index]}
for z in coords.values():assert len(z)==13330 and list(z.columns[-2:])==['LUOUMAP_1','LUOUMAP_2']
labs=sorted(md.old_cluster.unique(),key=lambda v:int(v.rsplit('C',1)[1]));palette={v:plt.get_cmap('tab20')(i) for i,v in enumerate(labs)}
order=np.random.default_rng(20260827).permutation(len(md))
def save(fig,n):
 fig.savefig(F/(n+'.png'),dpi=180,bbox_inches='tight');fig.savefig(F/(n+'.svg'),bbox_inches='tight');plt.close(fig)
def paired_umap(field,n,title):
 values=md[field];categories=sorted(values.unique());colors=palette if field=='old_cluster' else {v:plt.get_cmap('tab20')(i%20) if i<20 else plt.get_cmap('Set2')(i-20) for i,v in enumerate(categories)}
 fig,axes=plt.subplots(1,2,figsize=(11.5,5.6))
 for ax,(arm,z) in zip(axes,coords.items()):
  xy=z.iloc[:,-2:].to_numpy();ax.scatter(xy[order,0],xy[order,1],s=2,c=[colors[v] for v in values.iloc[order]],alpha=.65,rasterized=True,linewidths=0)
  ax.set_aspect('equal');ax.set_xticks([]);ax.set_yticks([]);ax.set_xlabel('UMAP1');ax.set_ylabel('UMAP2');ax.set_title(f'{arm}：'+('13,777基因（复用对照）' if arm=='COMMON' else '14,275基因（恢复498行）'),fontsize=12)
  if field=='old_cluster':
   for v in labs:
    pt=np.median(xy[values.eq(v)],axis=0);ax.text(*pt,v.replace('LUO_V1_',''),ha='center',fontsize=9,bbox=dict(boxstyle='round,pad=.1',fc='white',ec='none',alpha=.65))
 handles=[Line2D([0],[0],marker='o',ls='',color=colors[v],markersize=5,label=v.replace('LUO_V1_','').replace('GSE314596_','')) for v in (labs if field=='old_cluster' else categories)]
 fig.suptitle(title,fontsize=15,y=1.02);fig.tight_layout();fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,-.10 if field=='old_cluster' else -.18),ncol=6 if field=='old_cluster' else 7,frameon=False,fontsize=8)
 fig.text(.08,-.17 if field=='old_cluster' else -.25,'GSE314596 · 固定13,330细胞 / 26 sample_batch · 同一H30 / 种子 / UMAP参数\n各图独立拟合、等比例坐标；仅点颜色跨图固定。旧H30标签是内部参照，不是生物真值。v1/run01',fontsize=9,color='#526477')
 save(fig,n)
paired_umap('old_cluster','01_fixed_cell_UMAP','只恢复映射漏掉的基因：用相同旧H30标签追踪同一批细胞')
paired_umap('sample_batch','02_sample_UMAP','同一批细胞，按样本查看局部聚集')

pairnames=['LUO_V1_C1__LUO_V1_C3','LUO_V1_C2__LUO_V1_C5','LUO_V1_C7__LUO_V1_C9'];short=['C1 / C3','C2 / C5','C7 / C9']
changes=pd.read_csv(T/'paired_boundary_changes.csv');summary=pd.read_csv(T/'boundary_change_summary.csv')
fig,axes=plt.subplots(1,2,figsize=(11.5,5.6),sharey=True)
for ax,sp in zip(axes,['pca','harmony']):
 ax.axhline(0,c='#6d7985',lw=1)
 for j,pair in enumerate(pairnames):
  z=changes[changes.space.eq(sp)&changes.pair.eq(pair)];v=z.delta_cross_MAPPED_minus_COMMON.to_numpy()*100
  jit=np.linspace(-.15,.15,len(z));ax.scatter(j+jit,v,c=np.where(v<0,'#167d9a','#bd794a'),s=24,alpha=.8)
  ax.hlines(np.median(v),j-.23,j+.23,color='#203346',lw=3)
  ax.text(j,1.02,f'n={len(z)}；中位{np.median(v):+.2f}',transform=ax.get_xaxis_transform(),ha='center',fontsize=9)
 ax.set_xticks(range(3),short);ax.set_title('Harmony前：PCA30' if sp=='pca' else 'Harmony后：30维',pad=35);ax.set_ylabel('跨界近邻比例配对变化（百分点）');ax.set_xlabel('负值：更少跨越旧边界；正值：更多跨越')
fig.suptitle('恢复基因后，高维边界没有普遍改善',fontsize=15,y=1.08)
fig.tight_layout();fig.text(.08,-.06,'每点一个sample_batch；每侧≥10细胞，同样本k20近邻，两个旧类别等权。黑线为配对变化中位数。\nGSE314596，固定细胞；共同拟合空间内限制样本评估，并非逐样本独立重跑。描述性比较。v1/run01',fontsize=9,color='#526477')
save(fig,'03_highdim_sample_boundaries')

pan=pd.read_csv(T/'paper_panel_boundary_support.csv')
genes=['TCF7','LEF1','CCR7','SELL','IL7R','CD44','NKG7','GZMK','GZMB','CCL5','LTB','MAL']
fig,axes=plt.subplots(1,2,figsize=(10,6.7),sharey=True)
for ax,arm in zip(axes,['COMMON','MAPPED']):
 z=pan.pivot(index='gene',columns='pair',values='median_delta_'+arm).reindex(index=genes,columns=pairnames)
 im=ax.imshow(z.to_numpy(),cmap='RdBu_r',vmin=-3,vmax=3,aspect='auto')
 ax.set_xticks(range(3),short);ax.set_yticks(range(len(genes)),[g+'（补充）' if g in ['LTB','MAL'] else g for g in genes]);ax.set_title(arm);ax.axhline(9.5,color='#687e8f',lw=.8,ls='--')
 for j in range(3):
  for i in range(len(genes)):
   val=z.iloc[i,j]
   if pd.notna(val):ax.text(j,i,f'{val:.2f}',ha='center',va='center',fontsize=8,color='white' if abs(val)>1.9 else '#203346')
fig.suptitle('marker面板的样本内方向基本保留',fontsize=15,y=1.01)
fig.subplots_adjust(right=.86,wspace=.15,bottom=.15);cax=fig.add_axes([.89,.21,.025,.63]);fig.colorbar(im,cax=cax,label='样本内 log2(CPM+1) 差的中位数',extend='both')
fig.text(.10,.01,'每对以前者减后者；相同细胞的RNA计数不变，仅归一化分母随恢复基因改变。\n色阶在±3截断，数字保留原值。LTB/MAL为补充排查，不是论文核心定义。\nGSE314596；C1/C3 23、C2/C5 25、C7/C9 15个可比较sample_batch；非疾病差异P值。v1/run01',fontsize=9,color='#526477')
save(fig,'04_marker_sample_support')

def link(q,label):return f'<a href="{html.escape(os.path.relpath(q,P).replace(os.sep,"/"))}">{html.escape(label)}</a>'
def img(n):return f'<img src="../../results/figures/LUO_MAPPING_FIXED_v1/{n}.png" alt="{n}">'
def tbl(z):return z.to_html(index=False,border=0,escape=True,float_format=lambda v:f'{v:.3f}')
tab=summary.copy();tab['边界']=tab.pair.map(dict(zip(pairnames,short)));tab['空间']=tab.space.map({'pca':'PCA','harmony':'Harmony'});tab['跨界比例配对变化_百分点']=tab.median_paired_cross_delta*100
tab=tab[['空间','边界','samples','跨界比例配对变化_百分点','samples_cross_decreased','samples_cross_increased','samples_tied','median_paired_silhouette_delta']].rename(columns={'samples':'样本数','samples_cross_decreased':'跨界减少','samples_cross_increased':'跨界增加','samples_tied':'相同','median_paired_silhouette_delta':'轮廓系数配对变化'})
rest=pd.read_csv(T/'restored_genes_with_sample_support.csv');rest['abs_effect']=rest.median_delta_MAPPED.abs()
rt=rest.sort_values(['pair','abs_effect'],ascending=[True,False]).groupby('pair').head(5)[['pair','gene','samples','median_delta_MAPPED','direction_agreement_MAPPED']].copy();rt['pair']=rt.pair.map(dict(zip(pairnames,short)))
rt=rt.rename(columns={'pair':'边界','gene':'源行名','samples':'样本数','median_delta_MAPPED':'样本内差的中位数','direction_agreement_MAPPED':'同向样本比例'})
cell=pd.read_csv(T/'cell_adjudication_summary.csv')
labels={'HOLD_CD4_BIASED_EXISTING642':'既有CD4偏向642：身份待定','PRIOR_APPROVED6_NO_CHANGE':'既有获批6个：原授权不变','HOLD_RNA_CODTECTION_NOT_DP_CERTIFIED':'CD4/CD8 RNA共检出：待定','HOLD_GAMMA_BOUNDARY_EXISTING_SIGNAL':'既有γδ组合边界：待定','CD8_PROTEIN_SUPPORTED_RNA_UNDETECTED':'RNA未检出，但有既有蛋白支持','HOLD_RNA_UNDETECTED_NO_ADT':'RNA未检出且无蛋白：待定','HOLD_RNA_UNDETECTED_OTHER_ADT':'RNA未检出、其他蛋白情况：待定','HOLD_OUTSIDE_KEEP_PROTEIN_SIGNAL':'旧KEEP外蛋白信号：待定','PRIOR_KEEP_WITH_CD8_PROTEIN_SUPPORT':'旧KEEP且有既有蛋白支持','PRIOR_KEEP_NO_NEW_ADJUDICATION':'其他旧KEEP：未作新身份认证','PRIOR_OUTSIDE_KEEP_UNCHANGED':'其他旧入口之外：保留原决定'}
cell['审阅分级']=cell.review_disposition.map(labels);cell['本次固定对照']=cell.in_fixed_test.map({True:'两臂均保留',False:'两臂均不加入'})
cell=cell[['审阅分级','本次固定对照','cells']].rename(columns={'cells':'细胞数'})
doc=f'''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>基因映射审定与固定细胞对照</title><style>
body{{font:16px/1.75 "Microsoft YaHei",sans-serif;background:#f0f4f7;color:#203346;margin:0}}main{{max-width:1170px;background:white;margin:auto;padding:35px 30px 70px}}h1{{font-size:29px;line-height:1.4}}h2{{font-size:23px;border-left:5px solid #167d9a;padding-left:13px;margin-top:38px}}h3{{font-size:18px}}.lead{{background:#eaf5f7;padding:20px 25px;border-radius:9px}}.warn{{background:#fff3e7;padding:16px 22px;border-left:4px solid #bd794a}}.meta,.note{{font-size:14px;color:#596c7f}}a{{color:#086e92;text-decoration:none}}a:hover{{text-decoration:underline}}img{{width:100%;height:auto;margin:18px 0}}table{{border-collapse:collapse;width:100%;font-size:13px;line-height:1.65;margin:20px 0}}th,td{{text-align:left;padding:10px;border-bottom:1px solid #dbe4eb;vertical-align:top}}th{{background:#edf3f7}}.scroll{{overflow-x:auto}}.cards{{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin:25px 0}}.card{{padding:18px;background:#f3f7fa;border-radius:8px}}.card b{{display:block;color:#167d9a;font-size:29px}}details{{border:1px solid #dbe4eb;padding:16px;margin:18px 0}}summary{{cursor:pointer;font-weight:bold}}@media(max-width:760px){{main{{padding:25px 15px}}.cards{{grid-template-columns:repeat(2,1fr)}}}}</style><main>
<div class="meta">2026-11-14 · LUO_MAPPING_FIXED_v1/run01 · 审定及独立计算完成</div>
<h1>恢复映射遗漏的基因后，重点边界没有普遍变得更清楚</h1>
<div class="lead"><strong>已验证：</strong>498行候选通过一对一映射核查，恢复后56行进入高变基因；共有计数和13,330个细胞完全一致。<br><strong>对照结果：</strong>C1/C3几乎不变，C2/C5方向不一致；C7/C9仅小幅改善，Harmony跨界比例配对变化中位为−0.30个百分点。<br><strong>结论边界：</strong>基因命名缺口值得修正，但本轮不支持其单独解释主来源的整体紧密结构；也不能据此证明数据无效、Harmony错误或天然连续状态。</div>
<div class="cards"><div class="card"><b>13,330</b>两臂相同细胞</div><div class="card"><b>498</b>恢复候选行</div><div class="card"><b>56 / 2,000</b>恢复行进入HVG</div><div class="card"><b>11 → 11</b>簇数相同，成员有变化</div></div>
<p>{link(T/'adjudicated_498_mapping_candidates.csv','已审定的498行映射')} · {link(T/'pending_cells_adjudication_evidence.csv.gz','待定细胞逐细胞证据与处置')} · {link(P/'审定与固定设计.md','冻结设计与参数')}</p>
<h2>1. 先审定什么，再执行什么</h2>
<p><strong>基因映射：</strong>498个候选对应五来源2,490条记录，重新逐项核对冻结HGNC：996条有原始ID支持，1,494条为唯一名称支持；未合并多对一计数。三个来源仍缺原始ID，因此这是有证据的名称映射适配，不能包装成原始比对参考已全部确认。</p>
<p>原13,777行全部保留，再加498行为14,275行。跨五来源仍需暂缓核实的509个旧共有行也保留；其中主来源本身无法唯一映射的是461行，其余是其他来源/交集层面的限制。2,072条未满足一对一条件的冲突记录暂不自动改名、合并或删除。</p>
<p>计算用主来源原行名作为稳定索引，标准名与ID写在映射表。<strong>单纯把标签文字改名不会创造表达差异</strong>；本轮真正改变的是通过名称对应恢复此前没进入交集的498行。归一化分母、HVG及后续空间因此变化，均是这一输入变化的后果。</p>
<p>{link(T/'accepted_mapping_all_five_source_evidence.csv','2,490条跨来源完整证据')} · {link(T/'all_source_conflict_decisions.csv','冲突审定与暂缓清单')} · {link(T/'old_common_rows_preserved_despite_mapping_holds.csv','509个旧共有行：暂缓映射但保留')} · {link(T/'main_source_feature_decisions.csv.gz','主来源每行执行决定')}</p>
<p><strong>待定细胞：</strong>对55,719个父T/NK作证据分级，重点清单覆盖3,464个细胞。审定的执行决定是保持既有边界标签，证据不足者继续待定；没有强行认证所有细胞身份，也没有整簇收进CD8。以下分级按优先级互斥显示，原始重叠证据仍完整保留。</p>
{tbl(cell)}
<div class="warn">本轮固定主来源旧13,330细胞，包括原642个CD4偏向候选，不因审阅标记增删。这样可以隔离映射影响；不是重新批准这些细胞全为CD8。原先获批的6个新增候选属于另一份15,687细胞对照，此次不加入两臂、不撤销原授权。其余来源及所有正式入口保持原状。</div>
<p>{link(T/'parent55719_cell_review_decisions.csv.gz','55,719个父细胞的证据分级')} · {link(T/'cell_adjudication_by_sample.csv','按来源/样本/原决定的流转表')}</p>
<h2>2. 相同细胞与方法，只有映射恢复不同</h2>
<p>COMMON使用13,777个基因，直接复用已验收对象；MAPPED使用14,275个基因，重新从计数完成标准化、高变基因、PCA、Harmony、邻居图、聚类和UMAP。两臂固定H30函数、样本字段、种子及环境，未扫描参数、未选择更好看的运行。</p>
{img('01_fixed_cell_UMAP')}
<p>两版均为11簇，但不是同一分区：细胞对应的ARI为<strong>{s['ARI_COMMON_MAPPED']:.3f}</strong>；HVG共有<strong>{s['HVG_shared']:,}/2,000</strong>，恢复候选中56个进入HVG。PCA k20邻居平均重叠<strong>{s['neighbor_overlap']['pca']:.1%}</strong>，Harmony为<strong>{s['neighbor_overlap']['harmony']:.1%}</strong>。这些变化证明恢复基因确实参与了计算，却不等于旧边界整体变清楚。</p>
<p class="note">颜色为旧H30内部参照，以条码对应新结果，不把不同版本同编号当同群。独立UMAP坐标可旋转、翻转或重排，本轮不以岛间空隙或外轮廓判断成败。</p>
<p>{link(T/'fixed_cell_cluster_crosswalk.csv.gz','逐细胞新旧分区对应')} · {link(T/'COMMON_MAPPED_cluster_crosswalk.csv','两版计算簇交叉表')} · {link(T/'HVG_gene_space_effects.csv','HVG变化清单')}</p>
<h2>3. 按样本看高维边界</h2>
{img('03_highdim_sample_boundaries')}
<div class="scroll">{tbl(tab)}</div>
<p>跨界比例负变化表示同一样本内更少近邻跨越旧两群边界；轮廓系数正变化表示分离略增强。表中是<strong>逐样本差值的中位数</strong>，不是两组总体中位数相减。旧标签不是生物真值，不能把每次跨界减少都等同于注释更正确。</p>
<ul><li><strong>C1/C3：</strong>Harmony 11个样本跨界减少、11个增加、1个相同，中位变化0；无一致改善。</li><li><strong>C2/C5：</strong>Harmony 12个减少、13个增加，中位+0.024个百分点；PCA中位−0.106个百分点，变化小且方向不一致。</li><li><strong>C7/C9：</strong>Harmony 10/15个减少，中位−0.301个百分点，轮廓系数中位+0.007；PCA中位仅−0.024个百分点。可称小幅改善，不能称两个状态已明显分开。</li></ul>
<p>以上是26样本共同拟合空间内、限制同样本邻居的描述性评估，不是26次独立上游重跑；sample_batch也未全部认证为独立供体。本轮只有固定种子的一次对照，不作疾病效应或统计显著性结论。</p>
<p>{link(T/'paired_boundary_changes.csv','每个样本的配对变化')} · {link(T/'boundary_by_sample.csv','各臂高维边界原值')} · {link(T/'highdim_summary.csv','高维邻域总体指标')} · {link(T/'depth_by_sample.csv','深度与前10维相关性')}</p>
<h2>4. marker与样本支持有无改变</h2>
{img('04_marker_sample_support')}
<p>固定成员的共同基因RNA原始计数和检出率不变。恢复基因导致归一化分母变化，但核心marker样本内方向基本保留：C7的TCF7/LEF1/CCR7/SELL偏高，C9的NKG7/GZMK/CCL5偏高。CD44在C7仍有RNA表达，但该对比的表达量更偏C9；作者没有规定CD44必须高于C9，所以这不能单独认证或否定stem-like。</p>
<p class="note">面板按来源解释：TCF7/CCR7/SELL/CD44及效应程序参照人源段落；LEF1是PVAT补充，IL7R用于小鼠naïve/记忆对照，LTB/MAL为本项目补充排查。没有把这些基因拼成统一的人源选入门。</p>
<p>498个恢复候选中，沿用此前描述性筛选（样本内绝对中位log2(CPM+1)差≥0.5、至少75%样本同向、至少一侧检出≥10%），C1/C3有15、C2/C5有7、C7/C9有25个得到支持。它们是可继续核查的差异候选，<strong>不是罗论文新增核心marker，也不是经过多重检验的显著基因</strong>。</p>
{tbl(rt)}
<p>恢复计数共1,162,172 UMI；每细胞恢复计数占新空间总计数的中位比例<strong>{s['median_restored_fraction_mapped']:.2%}</strong>。不能把恢复多少计数直接换算成分离改善百分比。</p>
<p>{link(T/'paper_panel_boundary_support.csv','论文与补充面板的样本支持')} · {link(T/'restored_genes_with_sample_support.csv','恢复基因的差异支持清单')} · {link(T/'paper_and_restored_genes_per_sample.csv.gz','逐样本表达量与检出率')} · {link(T/'restoration_by_sample.csv','逐样本恢复计数')}</p>
<h2>5. 样本、身份和罗论文的解释边界</h2>
{img('02_sample_UMAP')}
<p>Harmony总体同样本近邻比例由7.828%变为7.820%，未见明显整体变化；这不证明批次效应已完全消除。PCA对应比例约57%，与Harmony图不同。父层CD4/CD8身份、测序深度、环境RNA与双细胞、不同病种/供体结构仍不能由这一次映射对照排除。</p>
<p><strong>方法来源：</strong>本轮故意固定此前H30方法适配版，而不是改成新收到GSE155512全组织代码参数；否则会同时改变两件事，不能判断映射影响。人冠脉图3.12、人颈动脉图3.11、PVAT图3.18和小鼠定义继续分别引用。作者人源最终CD8入口及完整映射尚缺，不能称“完全复刻罗论文”。</p>
<p>TCF7高群的身份和状态判断沿用上轮多marker及蛋白限制：C7符合部分TCF7高记忆转录特征，naïve/早期记忆仍是替代解释；C9偏效应记忆程序。此次未做功能验证，未给任何群新增stem-like/Tpex正式标签。{link(ROOT/'reports/基因ID与父TNK_CD4CD8边界核查_20261114_v1/论文定义与裁决边界.md','原论文页码、作者代码位置与定义差异')}</p>
<h2>6. 结论与下一步</h2>
<p><strong>已验证：</strong>映射遗漏造成真实的信息损失，恢复后部分HVG和分区改变，但三组边界没有普遍改善。它不是当前证据支持的单一主要原因。</p>
<p><strong>尚不能确定：</strong>紧密结构中，身份混合、深度/污染、方法及真实连续状态各占多少；也不能将这个主来源单队列结果直接推广为五来源全图的最终答案。</p>
<p><strong>建议下一步进行什么：</strong>先将已验证的记忆/效应程序与待定谱系边界分别描述，集中审阅父T/NK中CD4偏向、双检出及NK/γδ边界细胞；如继续检验入口影响，应保持本次基因空间和方法固定，另作独立入口对照。当前未启动该下一步，未继续调UMAP。</p>
<h2>7. 环境、参数与完整性</h2>
<p>真实环境合成预检PASS后才读取已验证缓存：R4.5.3、Seurat5.6.0、Harmony2.0.5、umap-learn0.5.12。LogNormalize10000、vst2000HVG、PCA30；Harmony sample_batch/theta2/lambda1/sigma0.1；k20/SNN、Louvain0.6；UMAP cosine/30邻居/min.dist0.3/500轮；种子20260827。完整显式选项保存在原H30函数，函数SHA与COMMON一致。</p>
<p>新任务4CPU/32GiB、UMAP单线程；COMMON直接复用，避免重复计算。新增完整预检约48秒、正式拟合约143秒，均exit0。前后旧输入/结果SHA一致，共有计数逐项一致；23个远端交付文件逐文件SHA通过。正式对象、名单、注释及旧图未覆盖。</p>
<p>{link(R/'delivery_QA.json','交付核验回执')} · {link(R/'delivery_manifest.json','交付文件哈希')} · {link(R/'mapping_independent_QA.json','映射再次核验')} · {link(R/'remote/preflight.json','真实环境合成预检')} · {link(R/'remote/MAPPED_done.json','正式计算完成回执')} · {link(R/'remote_manifest.json','下载清单')} · {link(R/'assessment.json','定量结论原值')} · {link(R/'config.json','冻结配置')}</p>
<p class="note">这是作者方法迁移背景下的单因素方法适配对照，不是作者原数据复现。审定输出与正式生物注释分开保留；待定不等于阴性或已排除。</p></main></html>'''
(P/'00_映射审定与固定细胞对照.html').write_text(doc,encoding='utf-8')
text='''已完成498行候选审定与固定13,330细胞的独立映射对照。保留旧13,777基因，新空间14,275；不合并多对一计数，不增删细胞，旧正式结果保留。\n\n恢复56个HVG，两版均11簇，ARI0.708。Harmony样本内跨界比例配对变化中位：C1/C3 0.00百分点（11/23减少），C2/C5 +0.024（12/25减少），C7/C9 −0.301（10/15减少）。PCA亦无普遍改善。核心marker方向保留。\n\n结论：命名缺口应修正，但现有证据不支持它单独解释整体紧密。身份混合、深度/污染、连续状态等贡献尚不能确定。本轮为H30方法适配对照，非完整罗原法复现。\n\n建议下一步集中审阅父T/NK身份边界，并在固定基因/方法下单独检验入口影响；不以继续调图制造确定结论。\n'''
(P/'结果解释.txt').write_text(text,encoding='utf-8')
print('Rendered four data figures and independent report.')
