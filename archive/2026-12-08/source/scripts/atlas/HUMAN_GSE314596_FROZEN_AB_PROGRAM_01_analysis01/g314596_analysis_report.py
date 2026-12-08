from pathlib import Path
import json,shutil
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from g314596_control import RUN,ROOT,sha,put
A=RUN/'analysis01';R=A/'remote';I=A/'inputs';T=A/'tables';F=A/'figures'
assert json.loads((A/'verification_receipt.json').read_text())['status']=='PASS'
allg=pd.read_csv(R/'programs/all_branches_all41.csv');g=allg[allg.branch=='P16'].copy();g=g.set_index('pathway',drop=False)
disc=pd.read_csv(I/'discovery.csv').set_index('pathway');ext=pd.read_csv(I/'GSE246315_all41.csv').set_index('pathway');core=g[g.core17].copy()
de=pd.read_csv(R/'de/P16/fixed853_effects.csv');s=pd.read_csv(T/'branch_summary.csv');cells=pd.read_csv(I/'cells.csv');members=pd.read_csv(I/'branch_members.csv')
def clean(d):
 d=d.rename(columns={'external_effect':'previous_template_external_effect'})
 d['current_analysis_status']='COMPLETED';d['same_direction_as_discovery']=np.where(d.estimable,np.sign(d.logFC)==np.sign(d.frozen_logFC),np.nan)
 return d
clean(de).to_csv(T/'P16_fixed853_complete.csv',index=False)
clean(de[de.fixed19]).to_csv(T/'P16_fixed19_complete.csv',index=False)
pd.concat([clean(pd.read_csv(R/f'de/{b}/fixed853_effects.csv')) for b in s.branch],ignore_index=True).to_csv(T/'all21_fixed853_complete.csv',index=False)
g.to_csv(T/'P16_all41_complete.csv',index=False)
allg.to_csv(T/'all21_all41_complete.csv',index=False)
comparison=g[['pathway','core17','eligible','size','NES','pval','padj_discovery17','padj_all','evidence_grade']].copy().rename(columns={c:'GSE314596_'+c for c in ['eligible','size','NES','pval','padj_discovery17','padj_all','evidence_grade']})
for name,d,cols in [('GSE253903',disc,['NES','FDR','size']),('GSE246315',ext,['NES','padj_discovery17','padj_all','size','evidence_grade'])]:
 for c in cols:comparison[name+'_'+c]=d[c].reindex(comparison.index)
comparison.to_csv(T/'three_cohort_all41.csv',index=False)
loo=allg[allg.branch.str.startswith('LOO_')]
ls=loo.groupby('pathway',sort=False).agg(evaluable_LOO=('NES','count'),NES_min=('NES','min'),NES_max=('NES','max'),same_discovery_n=('same_direction',lambda v:v.eq(True).sum()),primary_FDR05_n=('padj_discovery17',lambda v:(v<.05).sum()),all_FDR05_n=('padj_all',lambda v:(v<.05).sum()))
ls['primary_NES']=g.NES;ls['primary_grade']=g.evidence_grade;ls.to_csv(T/'leave_one_all41_summary.csv')
branches=['P16','P_sameU','U11','P16_depth','U11_depth']
sens=allg[allg.branch.isin(branches)].copy();sens.to_csv(T/'five_branch_all41_sensitivity.csv',index=False)
gd=[]
for b in s.branch:
 d=pd.read_csv(R/f'de/{b}/fixed853_effects.csv');d=d[d.fixed19];gd.append(clean(d))
gd=pd.concat(gd,ignore_index=True);gd.to_csv(T/'all21_fixed19_complete.csv',index=False)
gdl=gd[gd.model.str.startswith('LOO_')].groupby('source_symbol').agg(evaluable_LOO=('logFC','count'),logFC_min=('logFC','min'),logFC_max=('logFC','max'),FDR853_05_n=('FDR_fixed853',lambda v:(v<.05).sum()),same_discovery_n=('same_direction_as_discovery',lambda v:(v==1).sum()))
gdl.to_csv(T/'leave_one_fixed19_summary.csv')
bg=cells[cells.frozen_naive_Tcm_like_annotation];cov=pd.crosstab([bg.patient_unit,bg.sampleID,bg.HF_etiology],bg.layer).reindex(columns=['A','B','C','U'],fill_value=0).reset_index();elig=pd.read_csv(I/'patient_eligibility.csv');cov=cov.merge(elig[['patient_unit','primary_eligible','U_eligible']],on='patient_unit',validate='one_to_one');cov.to_csv(T/'background_patient_ABCU_coverage.csv',index=False)
clinical_primary=cells[cells.cell_key.isin(members[members.branch=='P16'].cell_key)].groupby(['HF_etiology','patient_unit']).size().reset_index(name='cells').groupby('HF_etiology').agg(patients=('patient_unit','nunique'),cells=('cells','sum'));clinical_primary.to_csv(T/'primary_descriptive_HF_coverage.csv')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
def label(p):return p.strip().replace('HALLMARK_','HM ').replace('REACTOME_','RE ').replace('_',' ').replace('ANTIGEN PROCESSING CROSS PRESENTATION','Antigen cross-presentation').replace('INTERFERON GAMMA RESPONSE','IFN-gamma response').replace('Tcell.exhaustion.(ZhangCell2017)','T-cell exhaustion (Zhang 2017)')
def save(fig,name):
 fig.savefig(F/(name+'.png'),dpi=180,bbox_inches='tight');fig.savefig(F/(name+'.pdf'),bbox_inches='tight');plt.close(fig)
order=core.pathway.tolist();yy=np.arange(len(order))
fig,ax=plt.subplots(figsize=(10.4,7.3))
for offset,(name,d,color,qcol) in zip([-.22,0,.22],[('GSE253903 discovery',disc,'#71717a','FDR'),('GSE246315 P8',ext,'#397cb5','padj_discovery17'),('GSE314596 P16',g,'#d4563c','padj_discovery17')]):
 z=d.reindex(order);xx=z.NES.to_numpy();q=z[qcol].to_numpy();valid=np.isfinite(xx);sig=valid&(q<.05)
 ax.scatter(xx[valid],yy[valid]+offset,s=40,edgecolors=color,facecolors='none',label=name,zorder=3)
 ax.scatter(xx[sig],yy[sig]+offset,s=40,color=color,zorder=4)
 for j in np.flatnonzero(~valid):ax.text(2.65,yy[j]+offset,'NA',color=color,fontsize=7,va='center')
ax.axvline(0,color='#b5b5b5',lw=.8);ax.set_yticks(yy,labels=[label(x) for x in order]);ax.invert_yaxis();ax.set_xlim(-2.65,2.95);ax.set_xlabel('NES (candidate A+B relative to reference)');ax.set_title('Frozen 17 discovery programs across three cohorts',loc='left',fontweight='bold');ax.legend(loc='lower right',frameon=False,fontsize=8);ax.grid(axis='x',alpha=.2)
fig.text(.01,.01,'GSE314596: 16 paired patients, cluster 6; edgeR 4.8.2 -> fgsea 1.36.2; v1.\nFilled: cohort-specific FDR < 0.05. NA: insufficient coverage. NES is not an effect-size meta-analysis.',fontsize=8)
fig.tight_layout(rect=[0,.065,1,1]);save(fig,'core17_three_cohort_NES')
heat=allg[allg.core17].pivot(index='pathway',columns='branch',values='NES').reindex(index=order,columns=s.branch)
qheat=allg[allg.core17].pivot(index='pathway',columns='branch',values='padj_discovery17').reindex_like(heat)
fig,ax=plt.subplots(figsize=(13.6,7.5));cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#eeeeee');im=ax.imshow(heat.to_numpy(),vmin=-2.4,vmax=2.4,cmap=cmap,aspect='auto')
for i in range(len(heat)):
 for j in range(len(heat.columns)):
  if pd.isna(heat.iloc[i,j]):ax.text(j,i,'NA',ha='center',va='center',fontsize=5,color='#777777')
  elif qheat.iloc[i,j]<.05:ax.text(j,i,'•',ha='center',va='center',fontsize=10,color='white' if abs(heat.iloc[i,j])>1.4 else 'black')
ax.set_yticks(yy,labels=[label(x) for x in order]);ax.set_xticks(np.arange(len(heat.columns)),labels=[x.replace('LOO_','omit ') for x in heat.columns],rotation=65,ha='right',fontsize=7);ax.set_title('All prespecified branches: core 17 NES and primary-family FDR',loc='left',fontweight='bold');fig.colorbar(im,ax=ax,label='NES',shrink=.65)
fig.text(.01,.01,'GSE314596 cluster 6; primary n=16, U-only n=11, LOO n=15; edgeR + fixed 41 fgsea, v1.\nDot: primary-family FDR < 0.05. Gray NA: size < 5. All branches use the frozen primary expression filter.',fontsize=8);fig.tight_layout(rect=[0,.07,1,1]);save(fig,'core17_all21_sensitivity')
d=de[de.fixed19].copy();fig,ax=plt.subplots(figsize=(9.7,7.5));yy=np.arange(len(d));ax.scatter(d.frozen_logFC,yy-.12,color='#71717a',marker='s',s=32,label='GSE253903 discovery')
valid=d.estimable.to_numpy();sig=(d.FDR_fixed853<.05).to_numpy();ax.scatter(d.loc[valid,'logFC'],yy[valid]+.12,facecolors='none',edgecolors='#d4563c',s=42,label='GSE314596 P16');ax.scatter(d.loc[sig,'logFC'],yy[sig]+.12,color='#d4563c',s=42)
for j in np.flatnonzero(~valid):ax.text(.95,yy[j]+.12,'NA (low expression)',fontsize=7,va='center',color='#666666')
ax.set_yticks(yy,labels=d.source_symbol);ax.invert_yaxis();ax.axvline(0,color='#aaaaaa',lw=.8);ax.set_xlim(-2.5,1.9);ax.set_xlabel('edgeR log2 fold change: A+B minus C+U');ax.set_title('Fixed 19 endpoints: complete evaluability and direction',loc='left',fontweight='bold');ax.legend(frameon=False,loc='upper left',bbox_to_anchor=(1.01,1));ax.grid(axis='x',alpha=.2)
fig.text(.01,.01,'GSE314596: cluster 6, 16 paired patients; raw-count pseudobulk, TMM, robust QL, v1.\nFilled circle: fixed-853 BH FDR < 0.05. Points are model estimates; no confidence interval is implied.',fontsize=8);fig.tight_layout(rect=[0,.065,1,1]);save(fig,'fixed19_effects')
def md(df):
 cols=list(df.columns);lines=['|'+'|'.join(map(str,cols))+'|','|'+'|'.join(['---']*len(cols))+'|']
 for row in df.itertuples(index=False,name=None):lines.append('|'+'|'.join('NA' if pd.isna(v) else f'{v:.4g}' if isinstance(v,(float,np.floating)) else str(v) for v in row)+'|')
 return '\n'.join(lines)
table=core[['pathway','size','NES','padj_discovery17','padj_all','evidence_grade']].copy();table['pathway']=table.pathway.str.strip()
de19=d[['source_symbol','reason','logFC','FDR_fixed853']].copy()
reasons=de.reason.value_counts().to_dict();verify=json.loads((A/'verification_receipt.json').read_text())
text=f'''# GSE314596：冻结 A/B 迁移、患者配对表达与固定41程序分析

任务 `HUMAN-GSE314596-FROZEN-AB-PROGRAM-01`；2026-10-17；版本 analysis01。

**EXECUTION COMPLETE / INDEPENDENT ARITHMETIC QC PASS / AWAITING CONTROLLER REVIEW。**

## 重要发现

已在批准的冻结cluster 6背景实际完成21个患者配对edgeR模型及对应21套固定41程序GSEA，退出0。主分析16患者、903个A+B候选、399个C+U参照。固定发现17程序中15可评、15/15与发现同向；12项主family BH<0.05，3项同向探索性，另2项因覆盖不足为NA。主分析的12项支持在全部16次留一中仍达到主family阈值；但U-only及U-only深度分支的支持数降为9和6，不能将留一稳定误写成对所有参照选择稳健。

主要重复方向为效应/细胞毒、IFN-γ响应等程序较低，MYC targets较高。IFN-γ NES −1.9315、主FDR 0.002773；MYC NES +2.1976、主FDR 0.002630。这是冻结RNA定义候选在本队列背景中的表达关联，不是Tpex、自我更新、纯naive身份或因果机制的证明。

固定19端点中14可评、8项固定853-BH<0.05，8项均与发现同向。CST7 log2FC −1.3454/FDR 0.0001302、GZMA −1.2327/0.0008698、HLA-DRB1 −1.4023/0.0006226；其余结果和5项低表达NA全量保留。14可评中TRAC、KLF2与发现反向，均未达该校正线，不能说19项全部复现。

## 1. 最小适配与此前方案的区别

唯一已批准的背景适配，是使用GSE314596既有reviewed partition的cluster 6（naive_Tcm_like，1,435细胞）。此前GSE246315采用作者精确注释 `IL7R+ Naïve CD8 T cell`，不是IL7R>0；GSE253903采用其冻结C1记忆/Tcm混合背景。这三个群体不是被证明严格等价的细胞类型。本轮不为追求等价而重聚类或调阈值。

现有全入口13,330 CD8及A1295/B1624/C5114/U5297保留；全基因33,538×13,330 raw RNA counts保留。标准化仍使用全入口，患者分位数仍用患者全入口；不在cluster 6内重新计算。cluster 6为A762/B242/C105/U326。原AB≥5、参照≥10及至少6患者要求不变，得到P16及U11；病例数变化是原规则作用于新队列的结果。

基因映射接口由旧Ensembl target改为本队列RNA层唯一精确symbol。原853个source ID/symbol及25个定义/选择基因剔除名单不变；832个symbol存在，21缺失。定义基因不进入853端点或GSEA排序；全基因表达筛选及edgeR拟合上下文仍按最终原脚本保留，不另删定义基因来改变归一化/离散度。

可借鉴的论文依据是按样本和既有亚群聚合整数计数，再采用edgeR等模型进行样本层面推断；muscat也允许聚类加人工注释定义待分析亚群。这支持当前框架，但不能证明本队列cluster 6等同于别队列IL7R-naive，亦不能解决RNA选群造成的选择依赖。[Crowell et al., Nature Communications 2020](https://www.nature.com/articles/s41467-020-19894-4)。本轮没有换用另一套模型寻找阳性。

## 2. 数据和临床映射

来源为服务器GSE314596_slim.rds的完整RNA层，经已冻结atlas逐键取出13,330细胞；其13,777共同基因与atlas计数逐项一致（前阶段回执）。原atlas depth来自不同基因范围，不能作为本次完整分母；本次使用全33,538基因重算UMI/nFeature，与slim元数据一致。当前计数副本SHA256为 `71ada4d6337d1cf3a6a776e3df36c33808754fe282eb33606a7b8da03b07746f`。

作者临床附件28行/35列与当前26 sample、26匿名Label逐键对应。全入口ICM12患者/4,884细胞，NICM9/5,930，Donor5/2,516。sample26按附件在新overlay由旧Donor纠正为ICM，原对象不改；MI是独立二元字段，不新建第四组。无细胞的样本不补入。原异常日期/BMI原样保留。这里的患者单位沿用作者Label桥，不声称基因型身份认证。

主分析临床覆盖仅作描述：

{md(clinical_primary.reset_index())}

模型没有比较ICM、NICM或Donor，也没有用疾病结果筛选程序。clinical和background历史文件中的PENDING/NOT_EXECUTED文字是保留的前阶段状态；本次completion_receipt及本报告为当前计算状态。原函数输出保留模板external_effect字段，正式汇总表将它明确改名previous_template_external_effect，并加current_analysis_status，避免误认尚未执行。

## 3. 实际统计实现

复用最终 `HUMAN_GSE246315_paired_replication_v1b.R` 的fit_base/qlfit/target_ql_test/fit_one函数原文，适配输入与分支入口；GSEA复用 `HUMAN_GSE246315_FROZEN41_run.R` 的bh/grade/run_branch函数原文。未执行旧队列的入口或重算旧结果。

按患者×候选/参照汇总raw整数计数；TMM；设计 `~ patient_unit + candidate_status`，系数candidate减reference。主设计32文库、秩17、名义残差df15。edgeR4.8.2、limma3.66.0、statmod1.5.2；robust QL，legacy=FALSE、dispersion=NULL、abundance.trend=TRUE、winsor尾部0.05/0.10，top.proportion按原公式。先全模型QL检验，再限制目标输出，保留最终v1b关于df上下文的修复。

primary filterByExpr参数min.count10、min.total.count15、large.n10、min.prop0.7不变；16对患者对应所需文库数14.2（整数观察实际至少15），不能照抄旧8人检查中的8。主过滤保留1,170基因，用于全部分支；853端点中763可评、69低表达、21映射不可用。固定853-BH仍以853为family，未将NA当零或缩小基因family。14个可评19端点的患者logCPM差值为描述，模型logFC不是ln1p均值差。

GSEA按全部763个可评冻结端点的logFC排序，不按P值截取；并列以source_feature_id排序。41原集合、fgsea1.36.2、seed25390341、10,000次置换、minSize5/maxSize500、scoreType std、gseaParam1。每分支先交集再评价覆盖；主family预定17项，其中15可检验，按原冻结实现对15个有限P做BH；全集41项中34可检验，对34个有限P另做BH，两套均列出。不是将主family15解释为事后挑15项。NA仍在所有41行中。

科学运行前分别在实际R环境运行原DE/GSEA合成预检，均PASS；随后主模型串行，独立分支2worker×1内部线程，GSEA亦2worker且每worker SerialParam。未安装/升级共享环境。

## 4. 主分析完整核心程序

{md(table)}

全集34可评、7NA，27/34与发现同向。15个可评主项NES与发现Pearson0.9882、Spearman0.7286；全集Pearson0.5765、Spearman0.6984。这些集合共享基因，相关系数只作描述，不作为34或15个独立重复的P值。

两项主NA为NK-like.activating、NK，交集都仅4基因。其余NA包括NK.receptor、NK-like.suppressive、Proliferating.T.cells、PID_NFAT_TFPATHWAY及RUNX3-BCL2L11集合。小集合及低覆盖继续显式标记，不能由程序名称认定细胞类型。

全集补充中TNFα/NFκB同向且FDR 0.002696；Progenitor.exhausted NES−1.6003、全集FDR0.04850，与发现反向，按OPPOSITE_DIRECTION报告，不能写成Tpex复现。PID_AP1亦反向且全集FDR0.03385。所有反向项均保留，不按显著与否挑图。

![三队列核心程序](figures/core17_three_cohort_NES.png)

## 5. 敏感性及贡献基因

{md(s[~s.branch.str.startswith('LOO_')][['branch','patients','candidate','reference','estimable','core_same','primary_support','primary_exploratory','core_direction_only']])}

16次LOO均保留15个主项同向；主分析12个支持项各16/16仍达主FDR<0.05。Central.memory仅3/16留一达到阈值，exhaustion集合1/16，proteasome0/16，不能由部分留一阳性升级主结论。完整逐项范围与次数在leave_one_all41_summary.csv。

U11仅保留11位有足够U参照的患者，因此同时交付同11患者C+U的P_sameU。P_sameU仍12个主支持，改为U-only后9个；深度限制U11_depth为6个。IFN-γ主FDR从P16的0.002773到U11的0.04139、U11_depth的0.09283；cross-presentation从0.01311到0.09153/0.18991；PD1 signaling从0.008474到0.04139/0.14165。方向保持，但显著性及幅度依赖参照与深度条件。MYC在五个非LOO分支主FDR均<0.05。深度分支沿用参照log1p全基因UMI/nFeature最小最大范围，仅限制候选，不重新挑患者。

所有集合的成员覆盖、leading edge、基因logFC原表均提供。CD8 cytotoxic leading edge为CCL4/CST7/GZMA/CD8A；PD1 signaling leading edge仅HLA-DRB1/HLA-DPB1，不能据集合名断言PD1受体功能。多个细胞毒/NK命名集合重复使用相同效应基因，不能计为多个独立机制证据。程序排序限定于发现853交集，不能当全转录组无偏通路发现。

![全部21分支](figures/core17_all21_sensitivity.png)

## 6. 固定19端点

{md(de19)}

XCL2/XCL1/ITM2C/HOPX/APOBEC3G低表达不可评，不能解释为没有功能。可评14项中12项同发现方向；TRAC、KLF2反向均不显著。全部21分支基因结果及逐患者logCPM差均保留，未仅报告8个显著结果。

![固定19效应](figures/fixed19_effects.png)

## 7. 独立核验和保全

独立Python核验{verify['checks']}项全部通过：重新按既有标签/患者/深度范围确定分支成员；从逐细胞16定义基因raw导出独立汇总21分支所有文库，整数误差0；从33,538基因主pseudobulk重算过滤；验证患者配对设计、系数方向、固定853与双程序BH、完整排序、ES及leading edge、分级与来源哈希。主logCPM独立公式最大误差{verify['independent_primary_logCPM_max_error']:.3g}，714个可评程序ES独立重算最大误差{verify['independent_ES_max_error']:.3g}。

服务器另以逐文库rowSums核对稀疏指示矩阵聚合，全部基因/全部分支最大误差0。三个保护对象（完整slim、旧atlas、此次完整入口counts）前后SHA一致，21份新pseudobulk RDS独立哈希封存；末次核查无本任务运行进程。原报告、旧结果、冻结成员/分区/规则未覆盖。

这些是同一执行者的独立算术实现及文件核验，不冒充独立专家或实验验证；没有第二次edgeR拟合或重复10,000置换。输出完整性、ES/BH正确不证明临床真实性或状态因果独立。当前跨背景适配、同RNA选择、低覆盖集合、共享贡献基因和疾病队列差异均限制解释。

## 8. 交付路径和停止范围

本目录analysis01含inputs/design_freeze、实际R驱动、冻结函数来源、21份DE/41程序结果、独立QA、PNG/PDF三图。tables下提供易读合并版：P16_all41_complete、three_cohort_all41、all21_all41_complete、P16_fixed853_complete、P16_fixed19_complete、all21_fixed19_complete、branch_summary及全部LOO摘要。remote/programs每分支有rank_input、leading_edge、member_coverage；remote/de每分支有设计、QC、参数、patient_deltas及fit_receipt。

大型新pseudobulk RDS保存在服务器同任务analysis01/pseudobulk/，本地保存主全基因counts.csv.gz和各分支设计/16基因核验表，路径与哈希见server_final_receipt.json。原完整入口矩阵不重复下载。

授权范围已完成，不启动临床组间模型、新聚类、轨迹、蛋白或TCR分析；原PAGA审阅与本任务无关。结论供统筹审阅，不代替跨队列科学验收。
'''
(A/'GSE314596_EVIDENCE_REPORT.md').write_text(text,encoding='utf-8')
put(A/'report_summary.json',dict(primary=s[s.branch=='P16'].iloc[0].to_dict(),fixed19_same_direction=int(((np.sign(d.logFC)==np.sign(d.frozen_logFC))&d.estimable).sum()),figures=[p.name for p in F.glob('*.png')]))
print('REPORT_AND_TABLES_COMPLETE',len(list(T.glob('*.csv'))),'tables; 3 PNG + 3 PDF')
