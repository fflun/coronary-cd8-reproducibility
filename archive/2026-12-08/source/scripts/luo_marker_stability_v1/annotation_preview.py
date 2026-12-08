"""Standalone, cluster-level annotation proposal. Never writes an input or Seurat object."""
from pathlib import Path
import sys,json,hashlib,platform,io,os,html
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager,patheffects
ROOT=Path(__file__).resolve().parents[2]
TAG='LUO_STATE_ANNOTATION_PREVIEW_v1'
RUN=ROOT/'results'/TAG/'run01'
T=ROOT/'results/tables'/TAG;F=ROOT/'results/figures'/TAG
REPORT=ROOT/'reports/罗论文主要状态与细分注释预览_20261023_v1'
D=ROOT/'results/LUO_UPSTREAM_SENSITIVITY_v1/run01/remote'
E=ROOT/'results/tables/LUO_HARMONY_MARKER_STABILITY_v1'
assert not RUN.exists()
for p in [RUN,T,F,REPORT]:p.mkdir(parents=True,exist_ok=False)
font=Path('C:/Windows/Fonts/msyh.ttc');assert font.exists()
font_manager.fontManager.addfont(str(font));plt.rcParams.update({'font.family':font_manager.FontProperties(fname=str(font)).get_name(),'font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42,'savefig.facecolor':'white'})

# Environment preflight uses synthetic values only, before reading study exports.
synthetic=pd.DataFrame({'barcode':['a','b','c'],'cluster':['C0','C1','C0']})
mapping={'C0':'A','C1':'B'};assert synthetic.cluster.map(mapping).value_counts().to_dict()=={'A':2,'B':1}
buf=io.StringIO();synthetic.to_csv(buf,index=False);assert pd.read_csv(io.StringIO(buf.getvalue())).equals(synthetic)
fig,ax=plt.subplots();ax.scatter([0,1],[1,0]);ax.set_title('合成环境预检');fig.savefig(RUN/'synthetic_preflight.png');plt.close(fig)
env=dict(status='LOCAL_PREFLIGHT_PASS',real_study_object_read=False,python=sys.version,numpy=np.__version__,pandas=pd.__version__,matplotlib=matplotlib.__version__,font=str(font),execution='local single process; no server, dependency installation or RDS access')
(RUN/'environment_preflight.json').write_text(json.dumps(env,ensure_ascii=False,indent=2),encoding='utf-8')

paperdir=ROOT/'reports/罗论文全文重读与UMAP核查_20261023_v2/evidence'
inputs=[D/'cell_context.csv',D/'cell_marker_expression.csv',D/'labels/H_sample30_original.csv',D/'embeddings/H_sample30_original.csv',D/'all_gene_cluster_sample_effects.csv.gz',E/'cluster_support_review.csv',E/'baseline_cluster_stability.csv',E/'focus_source_support.csv',E/'focus_marker_summary.csv',E/'focus_direct_pair_panel.csv',E/'cluster_retention_recommendations.csv',ROOT/'PROJECT_CURRENT.md',ROOT/'STATUS.md']+[paperdir/f'page_{n:03}.txt' for n in [32,33,40,41,48,49,58]]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
manifest=[dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=sha(p)) for p in inputs]
(RUN/'input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
authorization=dict(task=TAG,scope='User-authorized standalone major/fine-state annotation preview based on existing markers and sample support',parent_version='H_sample30_original',cell_membership='all 16323 frozen cells; assignments inherit C0-C12 only',formal_annotation_write=False,old_results_write=False,recluster=False,refit_umap=False,new_gene_gate=False,new_score=False,merge_graph=False,marker_statistics='Reuse previous descriptive sample-batch paired RNA contrasts; no new differential testing',paper_thresholds='No numeric RNA hi/lo or positivity threshold reported; never substitute detection >0 as an annotation gate')
(RUN/'preview_config.json').write_text(json.dumps(authorization,ensure_ascii=False,indent=2),encoding='utf-8')
ctx=pd.read_csv(D/'cell_context.csv',keep_default_na=False)
labs=pd.read_csv(D/'labels/H_sample30_original.csv');umap=pd.read_csv(D/'embeddings/H_sample30_original.csv');expr=pd.read_csv(D/'cell_marker_expression.csv')
assert len(ctx)==16323 and ctx.barcode.is_unique
assert all(z.barcode.equals(ctx.barcode) for z in [labs,umap,expr])
clusters=labs.cluster.str.replace('LUO_V1_','',regex=False)
expr=expr.rename(columns={'HLA.DRA':'HLA-DRA','HLA.DRB1':'HLA-DRB1'})
genes=[x for x in expr if x!='barcode'];assert len(genes)==45
support=pd.read_csv(E/'cluster_support_review.csv').query("version=='H30'")
stability=pd.read_csv(E/'baseline_cluster_stability.csv')
allgene=pd.read_csv(D/'all_gene_cluster_sample_effects.csv.gz')
allgene=allgene[allgene.branch=='H_sample30_original'].copy();allgene['cluster']=allgene.cluster.str.replace('LUO_V1_','',regex=False)

# A display hierarchy, not a claim that computational clusters are independent types.
major={
 'M1':('TCF7高／记忆归巢富集','TCF7-high memory/homing-enriched','#326aa1'),
 'M2':('记忆伴效应边界（待定）','Memory-effector boundary, provisional','#d59629'),
 'M3':('效应相关（TCF7lo侧候选）','Effector-associated, relative TCF7-low-side candidate','#4c8b70'),
 'U':('基础状态未定','Unresolved base state','#979da5')}
# Mapping is expert interpretation of frozen evidence; no per-cell expression gate.
rows=[
 ('C0','M3','GZMK伴即时早期／应激表达','即时早期/应激','PDF40/41/49/58','近似人源GZMK效应侧；不是独立谱系','主要状态中等；细分程序较强','保留；不与C6直接合并'),
 ('C1','M3','GZMK效应相关-I','无额外程序指定','PDF49/58','支持效应侧；不把C1/C3当两种已证实类型','主要状态中等；C1/C3边界待核','与C3共享主要状态，保留原簇和不同细分标签'),
 ('C2','M3','IL7R伴细胞毒—响应较高','即时早期/应激（相对C5）','PDF40/49','IL7R单独不能归TCF7hi；效应与记忆表达并存','主要状态中等；与C5响应差异有重复支持','与C5共享主要状态，保留两个响应子状态'),
 ('C3','M3','GZMK效应相关-II；MS4A1待核','混合谱系/污染线索待核','PDF49/58','GZMK/TOX支持表达背景；MS4A1不证明B细胞','暂定；需要污染和深度核查','与C1共享主要状态，不合并或剔除成员'),
 ('C4','U','来源相关、基础状态未定','来源/复杂度待核','无直接一一对应','不能强塞论文三类','不足','保留C4，不直接与C10合并'),
 ('C5','M3','IL7R伴细胞毒—响应较低','相对C2响应较低；不等于静息','PDF40/49','IL7R单独不能归TCF7hi；与C2共享宽背景','主要状态中等；与C2响应差异有重复支持','与C2共享主要状态，保留细分状态'),
 ('C6','M3','HLA-II伴活化／细胞毒表达','HLA-II/活化相关','PDF40/41/49','近似效应侧；不直接命名耗竭或Tpex','主要表达程序较强；正式身份待核','保留；不与C0直接合并'),
 ('C7','M1','Naive/Tcm相关记忆归巢群；未分辨','效应/细胞毒表达较低','PDF40/41/48/49/58','TCF7高侧成立；纯Naive与混合效应型Tcf7hi均未被严格证实','表达程序较强；论文精确身份未定','重点保留全部1108细胞；不按单基因删选'),
 ('C8','M3','NKG7/GZMB/PRF1强细胞毒表达','强细胞毒转录程序','PDF40/41/58','最接近论文TCF7lo强细胞毒侧；不证明终末命运','表达程序较强；T/NK谱系仍需多标记核验','保留；不改标NK或TEMRA'),
 ('C9','M2','SELL/IL7R伴GZMK/NKG7边界群','记忆伴效应；跨PC不稳定','PDF40/48/49','接近记忆+效应组合方向，但TCF7/CCR7对其余细胞不稳定富集','待定；不命名确定TCF7hi目标群','保留边界标签；不与C7或C0直接合并'),
 ('C10','U','DDIT3相关、弱边界未定','DDIT3/应激相关','无直接一一对应','单一应激marker不足以映射论文三类','不足','保留C10，不直接与C4合并'),
 ('C11','U','MKI67/TOP2A增殖程序','增殖','PDF40（原文prolif.DP不能等同本群）','增殖不是基础记忆/效应身份；不能由增殖推定DP','增殖程序较强；基础状态未定','保留程序；不把它硬归TCF7hi或TCF7lo'),
 ('C12','U','IFIT1/ISG15应答程序','IFN相关','无直接一一对应','IFN不等于耗竭、Toxhi或Tpex','程序稳定但仅5个合格批次/1来源','保留程序；基础状态未定')]
mapping=pd.DataFrame(rows,columns=['H30_cluster','preview_major_code','preview_fine_state','preview_overlay_program','paper_anchor','paper_correspondence','interpretation_confidence','retention_note'])
mapping['preview_major_state']=mapping.preview_major_code.map(lambda c:major[c][0])
mapping['preview_major_english']=mapping.preview_major_code.map(lambda c:major[c][1])
mapping['evidence_level']='PROPOSED_INTERPRETATION_OF_VERIFIED_RNA_EVIDENCE'
mapping['preview_only']=True
mapping=mapping.merge(support.drop(columns='version'),left_on='H30_cluster',right_on='cluster',validate='one_to_one').drop(columns='cluster')
mapping=mapping.merge(stability[['H30_cluster','H40_cluster','H50_cluster','core_fraction_original','mutual70_all','stable_panel']],on='H30_cluster',validate='one_to_one')
assert len(mapping)==13 and mapping.cells.sum()==16323 and set(mapping.H30_cluster)==set(clusters)
def save(df,name):df.to_csv(T/name,index=False,encoding='utf-8-sig')
save(mapping,'13簇_主要状态与细分状态_预览.csv')
preview=ctx[['barcode','dataset','sample_batch']].copy();preview['original_H30_cluster']=clusters
for col in ['preview_major_code','preview_major_state','preview_fine_state','preview_overlay_program','interpretation_confidence','evidence_level']:
 preview[col]=clusters.map(mapping.set_index('H30_cluster')[col])
preview['preview_only']=True;preview['formal_annotation_changed']=False
assert preview.barcode.equals(ctx.barcode) and preview.notna().all().all()
save(preview,'逐细胞_仅预览映射_不写回对象.csv')
main=mapping.groupby(['preview_major_code','preview_major_state'],sort=False).agg(cells=('cells','sum'),clusters=('H30_cluster',lambda x:';'.join(x))).reset_index();main['fraction_of_frozen_input']=main.cells/16323
save(main,'主要状态_细胞数_仅描述.csv')
sample=preview.groupby(['dataset','sample_batch','preview_major_code','preview_major_state'],sort=False).size().rename('cells').reset_index();save(sample,'各批次预览状态构成_非疾病检验.csv')

stats=[]
for c in mapping.H30_cluster:
 x=expr.loc[clusters==c,genes]
 for gene in genes:
  stats.append(dict(cluster=c,gene=gene,cells=len(x),mean_lognorm=x[gene].mean(),pct_detected=(x[gene]>0).mean()))
stats=pd.DataFrame(stats).merge(allgene[['cluster','gene','matched_batches','sources','median_log2CPM_difference','positive_fraction','positive_consistent']],on=['cluster','gene'],validate='one_to_one')
save(stats,'45marker_表达与既有样本支持.csv')
focusgenes=['TCF7','LEF1','SELL','CCR7','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','CCL5','CD3D','CD3E','CD8A','CD8B','TRDC','LYZ','LST1','MS4A1']
focusstats=stats[stats.cluster.isin(['C7','C9','C8'])&stats.gene.isin(focusgenes)];save(focusstats,'C7_C9_C8_定义关键证据.csv')
direct=pd.read_csv(E/'focus_direct_pair_panel.csv');direct=direct[(direct.branch=='H30')&(direct.other_cluster=='C9')&direct.gene.isin(focusgenes)]
save(direct,'C7对C9_已有配对差异.csv')

paper=[
 ('Naive CD8T','PDF40／正文24','Tcf7高，Sell/Ccr7表达，Cd44阴性描述','C7记忆归巢强，但CD44检出67.7%，不能标纯Naive','不把RNA零值当蛋白阴性；不建立CD44硬门'),
 ('Tcf7hi CD8T（小鼠）','PDF40–41／正文24–25','记忆Sell/Ccr7/Il7r + 效应Cd44/Nkg7；另见Xcl1/Cd7/Ctla2a差异','C7记忆轴最强、效应轴较弱；C9效应更明显但记忆富集不完整','两群均不能直接认证为论文目标；小鼠基因不直接构成人硬门'),
 ('Tcf7lo CD8T（小鼠）','PDF40–41／正文24–25','Tcf7较低，Nkg7/Gzmb等细胞毒性较高','C8最接近强细胞毒侧；其他M3子群是较宽效应背景','不把相对低写成TCF7阴性；不推断终末命运'),
 ('人颈动脉TCF7hi相关群','PDF48–50／正文32–34','作者结合CCR7/SELL/CD44与相对最高TCF7检出比例35.7%','C7相对TCF7和归巢组合最强；C9更偏混合方向但证据较弱','35.7%是作者群体结果，不是可移植阈值'),
 ('人PVAT三状态','PDF58–59／正文42–43','五计算簇归纳三类；Tcf7hi侧CD44/SELL，另分GZMK/PRF1的Tcf7lo侧；LEF1为高群差异基因','可借鉴计算簇与主要状态分层；M3保留GZMK、IL7R伴毒性、HLA-II、强细胞毒子状态','不强制我们的13簇归三个确定类型'),
 ('干性UCell基因集','PDF32–33／正文16–17','Tcf7/Sell/Il7r/Ccr7','本次不新增UCell；LEF1作为支持证据，不冒称原四基因集成员','高评分也不能单独分开Naive和混合效应型高群')]
paper=pd.DataFrame(paper,columns=['原文状态或方法','原文位置','原文依据_转述','本项目对照','适配与限制']);save(paper,'罗论文定义_逐项对照与适配.csv')

# All plotted points use byte-identical coordinate input; only diagnostic colors differ.
order=np.random.default_rng(20260827).permutation(len(ctx))
origcolors=dict(zip(mapping.H30_cluster,['#356EAF','#DC8B39','#419A87','#B45281','#8B79B2','#A8A235','#68B3C7','#B85B45','#517A50','#BF94B8','#7B6345','#587B9E','#CF9E57']))
foot='独立注释预览｜16,323冻结细胞 / Harmony30｜原UMAP坐标不变｜sample_batch不是已确认独立供体｜2026-10-23 v1'
def finish(fig,name,bottom=.10):
 fig.text(.015,.015,foot,fontsize=8,color='#536271');fig.tight_layout(rect=[0,bottom,1,.94])
 for ext in ['png','pdf']:fig.savefig(F/(name+'.'+ext),dpi=170,bbox_inches='tight')
 plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(16,8.5))
for ax,mode in zip(axes,['original','preview']):
 colors=[origcolors[c] for c in clusters] if mode=='original' else [major[c][2] for c in preview.preview_major_code]
 ax.scatter(umap.UMAP1.iloc[order],umap.UMAP2.iloc[order],c=np.array(colors)[order],s=2,alpha=.7,linewidths=0,rasterized=True)
 for c in mapping.H30_cluster:
  xy=umap.loc[clusters==c,['UMAP1','UMAP2']].median();ax.text(*xy,c,ha='center',fontsize=9,weight='bold',path_effects=[patheffects.withStroke(linewidth=2.3,foreground='white')])
 ax.set(title='原13个计算簇：成员保留' if mode=='original' else '主要状态预览：同色不代表重新聚类或合并',xlabel='UMAP 1',ylabel='UMAP 2',aspect='equal')
 ax.spines[['top','right']].set_visible(False)
handles=[plt.Line2D([],[],color=major[c][2],marker='o',linestyle='',label=f'{c} {major[c][0]} (n={int(main.loc[main.preview_major_code==c,"cells"].iloc[0])})') for c in major]
fig.legend(handles=handles,loc='lower center',bbox_to_anchor=(.5,.035),ncol=2,frameon=False,fontsize=9)
fig.suptitle('主要状态 × 原计算簇：独立预览，未改变细胞或坐标',fontsize=17);finish(fig,'01_原簇与主要状态_同坐标预览',.13)

selected=['TCF7','LEF1','SELL','CCR7','IL7R','CD44','NKG7','GZMK','GZMB','PRF1','CCL5','HLA-DRA','HLA-DRB1','PDCD1','TOX','FOS','JUN','MKI67','TOP2A','IFIT1','ISG15','MS4A1']
clorder=['C7','C9','C1','C3','C0','C5','C2','C6','C8','C4','C10','C11','C12']
mu=stats.pivot(index='cluster',columns='gene',values='mean_lognorm').loc[clorder,selected];pct=stats.pivot(index='cluster',columns='gene',values='pct_detected').loc[clorder,selected]
z=(mu-mu.mean())/mu.std(ddof=0).replace(0,np.nan);z=z.fillna(0).clip(-2,2)
fig,ax=plt.subplots(figsize=(15.5,8.5))
for i,c in enumerate(clorder):
 im=ax.scatter(np.arange(len(selected)),np.full(len(selected),i),s=120*pct.loc[c],c=z.loc[c],cmap='RdBu_r',vmin=-2,vmax=2,edgecolors='none')
ax.set(xticks=range(len(selected)),xticklabels=selected,yticks=range(len(clorder)),yticklabels=[f'{c} | {mapping.set_index("H30_cluster").loc[c,"preview_major_code"]}' for c in clorder],ylim=(len(clorder)-.4,-.7))
ax.tick_params(axis='x',rotation=60);ax.grid(axis='y',alpha=.12);fig.colorbar(im,ax=ax,label='逐基因跨簇标准化均值（截断±2）')
for n in [.1,.5,1]:ax.scatter([],[],s=120*n,c='#637480',label=f'{n:.0%} 检出')
ax.legend(loc='lower left',bbox_to_anchor=(0,-.25),ncol=3,frameon=False)
fig.suptitle('记忆归巢、效应与叠加程序：名称必须同时看多轴证据',fontsize=17)
fig.text(.02,.055,'点大小仅表示RNA检出比例；颜色为各基因内部相对值，不是逐细胞分类阈值。证据来自原RNA；未新增差异检验。',fontsize=9)
finish(fig,'02_主要与细分状态_marker证据',.16)

fig,axes=plt.subplots(1,2,figsize=(13.5,6.5))
key=['TCF7','LEF1','SELL','CCR7','IL7R','CD44','NKG7','GZMB']
for j,c in enumerate(['C7','C9','C8']):
 d=stats[stats.cluster==c].set_index('gene').loc[key]
 axes[0].bar(np.arange(len(key))+(j-1)*.24,100*d.pct_detected,width=.23,label=c)
axes[0].set(xticks=range(len(key)),xticklabels=key,ylabel='RNA检出比例（%）',title='群体表达：不要求每个细胞同时阳性');axes[0].tick_params(axis='x',rotation=45);axes[0].legend()
d=direct.set_index('gene').loc[['TCF7','LEF1','CCR7','SELL','CD44','NKG7','GZMK','PRF1']]
axes[1].barh(d.index[::-1],d.focus_minus_other.iloc[::-1],color=['#326aa1' if v>0 else '#d59629' for v in d.focus_minus_other.iloc[::-1]])
axes[1].axvline(0,color='#444',lw=.7);axes[1].set(xlabel='C7 − C9：配对log2(CPM+1)差中位数',title='15个配对批次：记忆轴与效应轴不同')
fig.suptitle('C7不能因TCF7高就直接等同罗论文“记忆伴效应型Tcf7hi”',fontsize=16);finish(fig,'03_C7定义与C9边界',.13)

def table(df):return df.to_html(index=False,border=0,escape=True,na_rep='未定',float_format=lambda v:f'{v:.3f}')
report='''# 罗论文主要状态与细分状态：独立注释预览

2026-10-23。本文件是提案，不是正式注释。固定Harmony30的C0–C12及全部16,323细胞；原坐标、原名单、原注释、旧图不变。所有逐细胞新列均以preview命名，单独导出，未写回Seurat对象。

## 核心判断

严格参照罗论文，必须同时区分记忆/归巢轴与效应/细胞毒轴；TCF7高本身不能把Naive相关群和作者的记忆伴效应型Tcf7hi群分开。论文没有给出可移植的RNA高/低数值阈值。本方案严格标明原文出处与适配，不声称跨物种、跨数据集的身份已经一一复刻。

预览分为四个显示层：M1记忆归巢富集（C7）；M2记忆伴效应边界待定（C9）；M3效应相关、TCF7lo侧候选（C0/C1/C2/C3/C5/C6/C8）；U基础状态未定（C4/C10/C11/C12）。四个显示层不是四种已认证细胞类型；U尤不代表四簇属于同一生物群。C11和C12仍分别标注增殖与IFN叠加程序。13个细分簇全部保留。

## TCF7、LEF1、CCR7这群怎样定义

预览中的成员严格等于原Harmony30 C7的1,108个细胞，不按TCF7>0、三基因共同阳性或其他新阈值增删。三版共同的1,026个细胞只是稳定性诊断集合，绝不是用来替换1,108个成员的新名单。

建议名称：主要状态“TCF7高／记忆归巢富集”；细分状态“Naive/Tcm相关记忆归巢群，尚未分辨”。其中Naive/Tcm相关是本项目的保守解释，不冒称罗论文的原始分类名。不直接命名“纯Naive”“已确认干细胞样”或“Tpex”。

支持：TCF7、LEF1、CCR7、SELL、IL7R五基因跨30/40/50 PC稳定；C7中检出率依次为64.4%、59.6%、70.4%、68.9%、97.2%。H30的21个合格sample_batch中，TCF7/LEF1/CCR7均相对其余细胞正向；与其余12个簇逐一配对比较，三基因也均通过先前描述门槛。T/CD8表达支持来自CD3D/CD3E/CD8A/CD8B等多个基因，仍不替代独立谱系或双细胞审核。

与纯Naive的差别：罗PDF40写Sell/Ccr7及Cd44阴性描述；C7仍有67.7%细胞检出CD44，所以不能照搬为纯CD44阴性Naive。RNA检出不能等同流式蛋白阳性，RNA零值也不能证明蛋白阴性。

与罗小鼠记忆伴效应型Tcf7hi的差别：原文同时强调Cd44/Nkg7与Sell/Ccr7/Il7r。C7虽有CD44/NKG7检出，但NKG7仅39.1%、GZMB1.8%，且CD44/NKG7/PRF1/CCL5在样本内相对其余细胞较低，不能把“有检出”当成效应程序已经足够。它是最稳定的TCF7高、记忆归巢群，不是已经认证的论文功能目标。

LEF1的角色：它支持该记忆相关表达组合，罗PDF58的人PVAT部分也报告LEF1差异；但罗表2.10的四基因干性集合为Tcf7/Sell/Il7r/Ccr7，不含LEF1。本预览未重算或改写UCell集合。

局限：C7有1,060/1,108细胞来自GSE314596（95.7%）；21个可配对批次均来自该来源。H40/H50目标群也约96%来自它，无法当作跨独立队列验证。49 sample_batch不等于49位供体，目标群的供体与疾病身份尚未解决。已有CD4面板列全零不能用来排除CD4混入。当前不能认定功能性干性、抗原经历、耗竭前体或自我更新能力。

## C9为什么另列，而不并入C7

C9保留377个细胞，显示名称为“SELL/IL7R伴GZMK/NKG7边界群”。其TCF7/SELL/CCR7/IL7R检出为42.2%/39.8%/25.2%/92.0%，NKG7/GZMK为82.8%/96.3%。15个配对批次里，C7相对C9的记忆归巢表达更高，而CD44/NKG7/GZMK/PRF1更低；两者不是同一种组合。

但是，C9对其余所有细胞的TCF7、CCR7并未通过既有稳定正marker条件，仅SELL/IL7R通过；C9在40/50 PC中大部分被其他大群吸收，且98.7%来自GSE314596。因此C9只能作为“记忆伴效应边界候选”，不能因它更像混合组合就直接替换为论文Tcf7hi目标，也不能认定它是C7到效应群的发育过渡。M2不是已验证的谱系阶段。

## 其余簇如何分层

C0/C1/C3放入同一效应相关主要层，分别保留即时早期/应激、GZMK-I、GZMK-II及污染线索；C1/C3有重复差异，未合并成员。C2/C5同属宽效应相关层，显示为IL7R伴细胞毒的两个响应子状态，较高/较低只指二者直接比较，不能解释为激活与静息的确定类型。C6保留HLA-II/活化及细胞毒表达，不改名Tpex或耗竭群。C8最接近论文强细胞毒的TCF7lo侧，保留NKG7/GZMB/PRF1标签，不推断终末分化或实际杀伤。

C4/C10保留未定状态：前者来源集中且缺少稳定正面板特征，后者仅有较弱DDIT3信号；不因相邻或50PC归并而强行赋予相同身份。C11保留MKI67/TOP2A增殖程序，C12保留IFIT1/ISG15应答程序，基础记忆/效应状态留空未定；不能把增殖等同罗的prolif.DP，也不能将IFN等同Toxhi/Tpex。

这是分层显示提案，未新增统计性合簇、未比较合并后疾病比例、未把不稳定的小簇删除。不同状态的细胞数仅是当前冻输入的描述，不是疾病结论。

## 原文和适配如何分开

原文依据：PDF40–41（正文24–25）的小鼠Naive/Tcf7hi/Tcf7lo；PDF48–50（正文32–34）的人颈动脉；PDF58–59（正文42–43）的人PVAT五簇归三类；PDF32–33（正文16–17）的方法及基因集。

本项目适配：小鼠符号对应人基因符号；用现有H30作描述基准；LEF1作辅助证据；保留未定与叠加程序；使用之前已完成的样本内描述对照支持名称。每侧至少10细胞、至少3批次、中位差至少0.5、方向至少75%、检出至少10%是我们诊断的描述门槛，不是罗的逐细胞注释规则，也不在本轮新增或调参。

已验证：冻标签、原坐标、既有表达和样本支持；本地合成环境预检；13簇全部覆盖、16,323细胞无增删、所有旧输入SHA前后一致。

待验证：上述生物学映射、纯Naive与记忆的区分、功能性干性、供体桥接、混合谱系/污染和技术因素。

计划未实施：任何正式注释替换、细胞删选、合簇、重算UMAP、疾病差异或新评分。

建议下一步进行什么：先审阅四个主要显示层和13个子状态名称，特别确认C7使用保守名称、C9保持待定；确认后再单独决定是否采纳正式注释。当前预览不触发正式修改。
'''
(REPORT/'注释方案与C7定义.md').write_text(report,encoding='utf-8')
def link(p,label):return '<a href="'+html.escape(os.path.relpath(p,REPORT).replace('\\','/'),quote=True)+'">'+html.escape(label)+'</a>'
body='<h1>罗论文主要状态与细分注释：独立预览</h1><p class="banner">仅为方案 · 全部16,323细胞和H30原簇保留 · 未写回正式注释 · UMAP坐标未变</p>'
body+='<p><b>关键：C7是最稳定的TCF7高／记忆归巢群；严格照原文，它还不能直接等同“记忆伴效应型Tcf7hi干细胞样群”。</b>预览保留Naive/Tcm相关但未分辨的名称，C9另列边界候选。</p>'
body+='<h2>主要显示层</h2>'+table(main.rename(columns={'preview_major_code':'代码','preview_major_state':'主要状态（提案）','cells':'细胞数','clusters':'原H30簇','fraction_of_frozen_input':'冻结输入内比例'}))
for p in sorted(F.glob('*.png')):body+='<figure>'+link(p,'<原尺寸>')+'<img src="'+os.path.relpath(p,REPORT).replace('\\','/')+'" alt="'+html.escape(p.stem)+'"><figcaption>'+html.escape(p.stem)+' · '+link(p.with_suffix('.pdf'),'矢量PDF')+'</figcaption></figure>'
body+='<h2>13簇逐一对应：主要状态、细分状态和样本支持</h2>'+table(mapping[['H30_cluster','cells','preview_major_state','preview_fine_state','preview_overlay_program','matched_batches','matched_sources','dominant_source_fraction','interpretation_confidence','retention_note']].rename(columns={'H30_cluster':'原簇','cells':'细胞数','preview_major_state':'主要状态（提案）','preview_fine_state':'细分状态（提案）','preview_overlay_program':'叠加程序/警示','matched_batches':'配对批次','matched_sources':'配对来源','dominant_source_fraction':'最大来源比例','interpretation_confidence':'解释把握','retention_note':'保留说明'}))
body+='<h2>逐项对照原文</h2>'+table(paper)
body+='<h2>C7、C9的定义与全部限制</h2>'
for line in report.splitlines():
 if not line:continue
 if line.startswith('# '):continue
 if line.startswith('## '):body+='<h3>'+html.escape(line[3:])+'</h3>'
 else:body+='<p>'+html.escape(line)+'</p>'
body+='<h2>独立文件与证据入口</h2><ul>'
for p in sorted(T.glob('*.csv')):body+='<li>'+link(p,p.stem)+'</li>'
for p,label in [(REPORT/'注释方案与C7定义.md','纯文本方案'),(RUN/'preview_config.json','预览范围'),(RUN/'environment_preflight.json','环境预检回执'),(RUN/'input_manifest.json','输入保全清单'),(ROOT/'reports/罗仁飞论文_全文精读_20261021/原文逐页对照.md','论文原文逐页对照'),(ROOT/'reports/Harmony稳定marker与簇取舍核查_20261023_v1/00_核查结果入口.html','既有marker和样本支持审核')]:body+='<li>'+link(p,label)+'</li>'
body+='</ul>'
css='body{font-family:Microsoft YaHei,sans-serif;max-width:1450px;margin:35px auto;padding:0 25px;color:#183247;background:#f4f7f9;line-height:1.8}.banner{background:#fff0cf;border-left:5px solid #d59629;padding:15px}table{display:block;overflow:auto;border-collapse:collapse;background:white;font-size:13px}td,th{border:1px solid #cedbe5;padding:9px;min-width:60px;text-align:left}th{background:#e5eff5}figure{background:white;padding:12px;margin:24px 0}img{width:100%;height:auto}a{color:#126591}h2{margin-top:35px}figcaption{font-size:13px;color:#536271}'
(REPORT/'00_主要状态与细分注释预览.html').write_text('<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>罗论文注释独立预览</title><style>'+css+'</style><body>'+body+'</body></html>',encoding='utf-8')
for item in manifest:assert sha(ROOT/item['path'])==item['sha256']
assert sha(D/'embeddings/H_sample30_original.csv')==next(x['sha256'] for x in manifest if x['path'].endswith('embeddings\\H_sample30_original.csv') or x['path'].endswith('embeddings/H_sample30_original.csv'))
assert preview.groupby('original_H30_cluster').size().to_dict()==clusters.value_counts().to_dict()
receipt=dict(status='PREVIEW_GENERATED_PENDING_VISUAL_QA',cells=16323,clusters=13,major_display_layers=4,source_labels_and_coordinates_unchanged=True,old_inputs_sha_unchanged=True,formal_annotation_changed=False,assignments_are_proposals=True,environment_preflight='PASS',script_sha256=sha(Path(__file__)))
(RUN/'generation_receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
print(main.to_string(index=False));print(str(REPORT/'00_主要状态与细分注释预览.html'))
