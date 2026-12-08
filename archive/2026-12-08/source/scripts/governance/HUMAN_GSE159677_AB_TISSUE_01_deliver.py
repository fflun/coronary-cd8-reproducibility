"""Render and package completed three-question descriptive outputs."""
import sys,json,hashlib,shutil,html
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages'))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
OUT=ROOT/'results/HUMAN_GSE159677_AB_TISSUE_01_v1'
PAT=['Patient_1','Patient_2','Patient_3']
def md(d):
 def v(x):
  if pd.isna(x):return 'NA'
  return f'{x:.6g}' if isinstance(x,float) else str(x).replace('|','/')
 return '| '+' | '.join(d.columns)+' |\n| '+' | '.join(['---']*len(d.columns))+' |\n'+'\n'.join('| '+' | '.join(map(v,r))+' |' for r in d.itertuples(index=False,name=None))
def write(path,text):
 p=OUT/path
 if p.exists():raise FileExistsError(p)
 p.write_text(text,encoding='utf-8')
def render():
 if (OUT/'receipts/FIGURES.json').exists():raise RuntimeError('Already rendered')
 plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
 q1=pd.read_csv(OUT/'tables/Q1_tissue_proportions.csv');four=pd.read_csv(OUT/'tables/Q3_four_cell_counts.csv')
 q2=pd.read_csv(OUT/'tables/Q2_within_arm_tissue_pairs.csv');q3=pd.read_csv(OUT/'tables/Q3_patient_gene_four_cells.csv')
 sets=json.loads((OUT/'inputs/FROZEN_SIX_SETS.json').read_text());files=[]
 def save(fig,name):
  for ext in ['png','pdf']:
   filename=f'{name}.{ext}';fig.savefig(OUT/'figures'/filename,dpi=170);files.append(filename)
  plt.close(fig)
 fig,axs=plt.subplots(1,3,figsize=(10,4.5),sharey=True)
 for i,p in enumerate(PAT):
  a=q1[q1.patient==p].set_index('tissue').loc[['PA','AC']];ax=axs[i]
  ax.plot([0,1],a.AB_percent,color=['#26739A','#A0602C','#7C5C96'][i],marker='o')
  for k,(t,r) in enumerate(a.iterrows()):ax.annotate(f'{int(r.AB)}/{int(r.n_CD8)}\n{r.AB_percent:.2f}%',(k,r.AB_percent),xytext=(0,10),textcoords='offset points',ha='center',fontsize=9)
  ax.set_xticks([0,1],['PA adjacent','AC core']);ax.set_xlim(-.25,1.25);ax.set_ylim(0,12);ax.set_title(p.replace('_',' '));ax.grid(axis='y',alpha=.2)
 axs[0].set_ylabel('A+B / all author CD8 (%)')
 fig.suptitle('GSE159677 | Q1: fixed candidate proportions')
 fig.text(.03,.025,'One fixed ABCU assignment on all 6,450 CD8; patient thresholds combine PA+AC. N=3 patients.\nNo tissue-specific top-quartile redefinition, P values or positive-rate threshold. v1 | 2026-10-20',fontsize=9)
 fig.tight_layout(rect=[0,.13,1,.94]);save(fig,'Q1_AB_proportion_pairs')
 # Exact counts; colour denotes only the existing descriptive coverage rule.
 order=[(s,p) for s in ['CD8_TEM','CD8_TEFF','all_CD8'] for p in PAT]
 cols=['AB_PA_n','CU_PA_n','AB_AC_n','CU_AC_n'];a=four.set_index(['state','patient']).loc[order]
 counts=a[cols].to_numpy();colors=np.where(counts==0,0,np.where(counts<20,1,2))
 from matplotlib.colors import ListedColormap
 fig,ax=plt.subplots(figsize=(9,6));ax.imshow(colors,cmap=ListedColormap(['#D7DEE3','#F4D8A6','#C2DCE7']),vmin=0,vmax=2,aspect='auto')
 for i in range(9):
  for j in range(4):ax.text(j,i,str(counts[i,j]),ha='center',va='center',fontsize=12)
 ax.set_xticks(range(4),['AB PA','CU PA','AB AC','CU AC']);ax.set_yticks(range(9),[s+' P'+p[-1] for s,p in order]);ax.set_title('Q3 | Four-cell coverage before interpreting differences')
 ax.axhline(2.5,color='white',lw=3);ax.axhline(5.5,color='white',lw=3)
 fig.text(.03,.03,'Grey: empty; amber: 1-19 cells; blue: >=20 (existing descriptive rule).\nTEM/TEFF are coarse author labels. all_CD8 is composition-sensitive context. N=3, no inference. v1',fontsize=9)
 fig.tight_layout(rect=[0,.12,1,.98]);save(fig,'Q3_four_cell_coverage')
 genes=sorted(q3.gene.unique())
 for question,df in [('Q2',q2),('Q3',q3)]:
  for metric in ['median','mean']:
   if question=='Q2':
    colkeys=[(arm,p) for arm in ['AB','CU'] for p in PAT]
    tmp=df[df.state=='all_CD8'];matrix=tmp.pivot(index='gene',columns=['arm','patient'],values='D_raw_nonempty_'+metric).reindex(index=genes,columns=pd.MultiIndex.from_tuples(colkeys))
    labels=[]
    for arm,p in colkeys:
     row=four[(four.state=='all_CD8')&(four.patient==p)].iloc[0];low=min(row[arm+'_PA_n'],row[arm+'_AC_n'])<20
     labels.append(arm+' P'+p[-1]+(' *' if low else ''))
    title='Q2 | within-arm AC - PA';rule='AB/CU within all_CD8. *: below existing20; raw arithmetic only. Qualified columns remain in CSV.'
   else:
    colkeys=order;matrix=df.pivot(index='gene',columns=['state','patient'],values='D_raw_nonempty_'+metric).reindex(index=genes,columns=pd.MultiIndex.from_tuples(colkeys))
    labels=[]
    for state,p in colkeys:
     row=four[(four.state==state)&(four.patient==p)].iloc[0]
     suffix=' NA' if not row.all_four_nonempty else ' *' if not row.existing_ge20 else ''
     labels.append(state.replace('CD8_','')+' P'+p[-1]+suffix)
    title='Q3 | (AB - CU) AC minus (AB - CU) PA';rule='* below existing20: raw arithmetic only; NA empty group. all_CD8 contextual, not matched memory.'
   vmax=float(np.nanmax(np.abs(matrix.to_numpy())));vmax=max(vmax,1e-10)
   pdfname=f'{question}_all224_raw_{metric}.pdf'
   with PdfPages(OUT/'figures'/pdfname) as pdf:
    for page,start in enumerate(range(0,224,56),1):
     block=matrix.iloc[start:start+56];fig,ax=plt.subplots(figsize=(11,14));cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#D0D0D0')
     im=ax.imshow(block.to_numpy(),cmap=cmap,vmin=-vmax,vmax=vmax,aspect='auto',interpolation='nearest')
     yl=[g+(' [shared]' if g in sets['shared_gamma_alpha'] else ' [gamma]' if g in sets['gamma_full'] else ' [alpha]')+(' [definition]' if g in ['CCL5','SELL'] else '') for g in block.index]
     ax.set_yticks(range(len(block)),yl,fontsize=7.5);ax.set_xticks(range(len(labels)),labels,rotation=45,ha='right',fontsize=8)
     for boundary in range(3,len(labels),3):ax.axvline(boundary-.5,color='black',lw=.7)
     ax.set_title(f'GSE159677 | {title}\n{metric} log1p(CP10K), page {page}/4',fontsize=11)
     fig.colorbar(im,ax=ax,shrink=.6,label='Raw descriptive difference; not a test statistic')
     fig.text(.025,.012,rule+'\nAll224, alphabetical; grey=unavailable (no zero fill). Fixed labels; N=3 patients, no tests/IFN scores.\nDefinition-associated CCL5/SELL retained and marked; other correlated selection effects remain. v1 | 2026-10-20',fontsize=8)
     fig.tight_layout(rect=[0,.065,1,1]);pdf.savefig(fig)
     png=f'{question}_all224_raw_{metric}_page{page}.png';fig.savefig(OUT/'figures'/png,dpi=150);files.append(png);plt.close(fig)
   files.append(pdfname)
 (OUT/'receipts/FIGURES.json').write_text(json.dumps(dict(status='RENDERED',files=files),indent=2),encoding='utf-8');print('FIGURES',len(files))
def report():
 qa=json.loads((OUT/'receipts/VERIFICATION.json').read_text());assert qa['status']=='PASS'
 labels=json.loads((OUT/'receipts/AB_TRANSFER.json').read_text());q1=pd.read_csv(OUT/'tables/Q1_paired_percentage_points.csv');four=pd.read_csv(OUT/'tables/Q3_four_cell_counts.csv')
 tally=pd.read_csv(OUT/'tables/member_direction_tallies.csv')
 q2t=tally[(tally.question=='Q2')&(tally.state=='all_CD8')&(tally.set_name=='gamma_full')&(tally.metric=='mean')&(tally.view=='raw_nonempty')][['patient','arm','positive','negative','exact_zero','unavailable']]
 q3t=tally[(tally.question=='Q3')&(tally.set_name=='gamma_full')&(tally.metric=='mean')&(tally.view=='raw_nonempty')][['state','patient','positive','negative','exact_zero','unavailable']]
 result=f'''# GSE159677：固定候选状态的三个组织问题 v1

2026-10-20。EXECUTION COMPLETE / DESCRIPTIVE ONLY / AWAITING CONTROLLER REVIEW / STOPPED。

**已验证：AB比例在患者1、3的AC中较高，患者2较低；缺乏一致的三患者组织方向。状态内IFN比较受候选覆盖限制：原>=20细胞描述性资格下，只有患者2的全CD8及TEM四格可评价，TEFF没有满足者。不能据低数量原始差值推断稳定的组织依赖机制。**

## 一次性冻结迁移及真实标签

全6,450既有作者CD8入口，ABCU={labels['counts']}。采用已有患者迁移函数，正式向量赋层1次；原独立标量实现核对6,450细胞，差异0。全基因UMI的log1p(CP10K)、gene-z ddof=1和全部原规则不变。z参考全入口等细胞权重；每患者合并两组织计算Q50/Q75，范围分别1,434/3,786/1,230。未按组织或TEM/TEFF重新计算阈值。

原253903代码按GSM core定阈值；本路线复用已经存在的patient_unit迁移，避免六组织分别定义top quartile。不是修改布尔规则，也不代表绝对跨队列细胞身份。AC细胞较多，合并参考分布仍受组织构成和细胞产量影响；未改为组织等权。

## Q1：AB/全部作者CD8

{md(q1)}

差值单位为百分点，不是相对变化百分比。A/B/C/U全部计数另表保留；没有把分位数或比例作为新阳性阈值。N始终为3独立患者。

## Q2：AB内与CU内的IFN成员AC−PA

沿用组织内逐基因mean、median和检出比例。8,064行完整组表达含TEM/TEFF辅助展开，4,032行组织配对含所有状态、两arm、患者和224成员。主问题为全CD8的AB/CU分别比较，其他状态不替代主项。

下面仅为gamma200均值的原始方向计数；不是评分、显著成员数或独立样本数。患者1、3的PA AB只有3、9细胞，原始非空差值显示但未获原>=20资格；CU三患者均可评价。中位数及检出率完整保留，不因稀疏而改主指标。

{md(q2t)}

主中位数也保留：AB患者1/2/3的gamma200正/负/零成员为8/20/169、11/7/179、11/17/169（各3项NA），与均值方向不能互换。唯一满足原20资格的AB患者2：均值104正/66负/27零，中位数11正/7负/179零；其CU均值127正/65负/5零。不能据此声称AB特异的整体IFN升降。

gamma200精确唯一197/200，alpha97为96/97，原224联合成员精确唯一221。MARCHF1/WARS1缺同名行、SOD2多行保留NA；BATF2全CD8计数为0，保留真实零。集合不删改，CCL5/SELL属于ABCU定义相关成员，图上标记而不移除；其他相关状态选择效应仍存在。

## Q3：作者粗状态内的差值之差

四格列为AB_PA、CU_PA、AB_AC、CU_AC。D=(AB_AC−CU_AC)−(AB_PA−CU_PA)，每患者、每基因、每汇总尺度分别计算；TEM、TEFF预先分开，全CD8仅作组成敏感背景。没有把组织学对比解释成因果DiD。

{md(four)}

**资格解释：** `D_raw_nonempty_*`在相应组均非空且基因可用时保存原始描述算术，所有低细胞数同时显示；不是合格推断。`D_existing_ge20_*`保留旧组织汇总代码的每贡献组>=20规则，未满足则NA。没有新增数值阈值，没把缺失表达填零。成员表的nonempty标记同时要求基因表达可用，实际细胞四格完整性以Q3_four_cell_counts为准。

患者1 TEFF两组织AB均0，全部D为NA；患者2 TEFF为2/2 AB，患者3为3/4 AB，仅有低数量原始描述。TEM患者1/3 PA AB为3/6，仅患者2四格均>=20。故不能声称已获得三患者同记忆背景复制。TEM/TEFF是作者粗标签，不等于纯中央记忆或全部成熟度匹配。

{md(q3t)}

唯一满足原20资格的TEM患者2，其gamma200的D中位数为5正/14负/178零，D均值为96正/94负/7零，均有3项NA。这里没有一致的集合整体方向判定，更没有三患者统计支持；保留全部成员原始幅度供审阅。

此表是gamma200均值D的原始成员方向计数，不是集合整体作用量。原>=20视图见同一完整表；完整224基因逐患者四格读数、组织内AB−CU及D均交付。没有把不同状态、相同患者或基因数当新增生物重复。

## 方法与证据边界

直接复用项目冻结z_scores/assign_layers/independent_labels；组织汇总公式沿用上一任务并封装成小组函数。新增仅为本队列接入、固定arm分组、六比例与D算术、覆盖/缺失标记和图文。未读RDS、未安装、未联网、未重新聚类、未运行IFN模块评分/DE/GSEA/统计模型/P或q、未追加深度限制。

作者对象raw_counts继承Cell Ranger aggr --normalize mapped，并非未下采样文库计数。既有注释继承Pauli参考，沿用原局限。外部方法仅采用父任务静态核查作为问题背景：Alsaigh2022考虑patient+condition，Smillie2019涉及交互；没有复现其统计检验。in-submission二次分析只借鉴表结构，不称正式发表，也未复制其细胞t.test。

3患者不足旧AB流程至少6配对的推断资格；5/10或20细胞数均不能替代患者数。本轮无新推断资格、无为了候选数量而调阈值。

## 核验与交付

{qa['check_records']:,}条核验记录PASS；独立算术最大误差{qa['max_independent_arithmetic_error']:.3g}；{qa['protected_files']}个源/旧结果文件SHA保持，包括之前组织概况、第三步、EF及冻结集合。核验数不是统计检验或患者数。实际标签与阈值、完整计数/比例、8,064组表达、4,032组织配对、2,016四格成员记录均保存。

待验证：低数量候选的稳定性、可比记忆身份、机制和任何程序整体推断。没有尚未完成或结果不确定的科学进程；本次限定执行完成后停止，不自动扩展。

- [ABCU逐细胞标签](../tables/ABCU_cell_labels.csv)；[患者阈值](../tables/patient_thresholds.csv)；[gene-z参考](../tables/gene_z_reference.csv)
- [Q1全部计数比例](../tables/Q1_tissue_proportions.csv)；[Q1三对百分点差](../tables/Q1_paired_percentage_points.csv)
- [组表达](../tables/group_member_expression.csv)；[Q2全体配对](../tables/Q2_within_arm_tissue_pairs.csv)
- [Q3四格细胞数](../tables/Q3_four_cell_counts.csv)；[Q3全部基因四格](../tables/Q3_patient_gene_four_cells.csv)
- [逐组集合覆盖](../tables/set_coverage_by_group.csv)；[全部成员方向计数](../tables/member_direction_tallies.csv)
- [最小改动清单](../tables/METHOD_REUSE_AND_CHANGES.csv)；[运行配置](../inputs/RUN_CONFIG.json)；[数值核验](../receipts/VERIFICATION.json)
'''
 write('reports/RESULTS.md',result)
 methods='''# 方法与最小修改 v1

直接源代码：scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py 的z_scores、assign_layers、independent_labels，AST提取原函数逐字保全；当前脚本没有导入旧任务驱动或运行其score/DE阶段。全原脚本及逐字函数片段在code；源SHA在inputs/RUN_CONFIG.json。

全入口6,450，16定义基因按已有精确映射；log1p(10000*count/counts_total)，全33,538基因分母。全入口gene mean/sampleSD(ddof1)，患者单位合并PA+AC，type7 Q50/Q75。A/B/C/U布尔判定、检测条件、先A再B再C顺序均原样复用。仅适配数据列和patient_unit；不转移246315特有IL7R-naive背景、不创建253903 HOLD_C6。

表达：源scripts/governance/HUMAN_GSE159677_PAIRED_IFN_CONTEXT_01.py中同一log1p尺度和median/mean/detected_fraction公式，封装为summarize_cells以适配arm。没有新增IFN单细胞/模块评分。全部224成员、真实零和原NA保留，16定义成员中的CCL5/SELL与IFN重叠，标注但不删改。

Q1：AB/(A+B+C+U)，每患者每组织；三对百分点差=100*(AB_AC/n_AC−AB_PA/n_PA)。A/B单列，不用比例定阳性。Q2：相同arm的AC−PA。Q3：各患者的(AB_AC−CU_AC)−(AB_PA−CU_PA)，分别在作者TEM/TEFF；全CD8只作粗背景。组内中位数/均值的差值之差不是单细胞配对、不是随访、不是因果DiD。

低数量与缺失：旧代码明确使用每贡献组>=20细胞的描述资格，保存在existing_ge20及D_existing_ge20_*。按照本次授权，同时提供所有非空组的D_raw_nonempty_*，不称其达到旧资格；空组或基因不可用均NA。实际四格数量、原始低数视图和原资格视图同时保留，不填零、不改阈值、不把旧六患者要求放宽。原四格资格对每患者判定，不删整个患者。所有view定义在真实赋层前的RUN_CONFIG中记录。

参考问题来源：父任务提供Alsaigh2022 Carotid.Art.Dis.scRNA_Seq cdb57c54c4d9857fe708f6201f1538d5327ad02e的~patient+condition、Smillie2019的~nGene+ident+ident:Health；只是方法问题参考。后者不含patient项；二者均非本次N3统计模型。TorkamaniLab/carotid-immune-scrnaseq为in-submission二次分析，不称正式发表。不下载/执行/重分发新作者仓库，未声称复制其检验。

预检：合成矩阵验证原向量与标量标签、患者分组、ties、零方差停止、D算术、20边界及绘图，真实数据之前PASS。依赖实际版本/位置见receipts/ENVIRONMENT_PREFLIGHT.json，无安装升级；1进程1线程，2GiB预算，小缓存无需并行重复读取。真实AB向量运行1次，标量核验1次；后续只复用已保存标签。代码/源结果SHA单独保全。模型、思考深度和fast设置未变。
'''
 write('reports/METHODS.md',methods)
 write('reports/MISSINGNESS.md','''# 缺失与描述资格

1. 细胞数为0是实际类别零；组表达、检出比例及依赖该组的差值为NA，不能填0。患者1 TEFF的PA/AC AB均0，所以该患者TEFF所有224成员D均NA。
2. MARCHF1、WARS1无同名行、SOD2多行，所有相关组表达和差值NA；不扩展映射规则。BATF2唯一行全CD8为0，非空组其表达真实0，空组仍NA。
3. `D_raw_nonempty_*`只要求所有所需组非空、成员可用，低数量显示并保留准确n；不称达到旧描述资格。`D_existing_ge20_*`保留每贡献组>=20条件，低数量变NA。该20来自旧组织汇总代码，未新设阈值。
4. Q2/成员Q3的nonempty布尔标记同时要求基因可用；纯细胞覆盖以Q3_four_cell_counts.csv为准。两种NA原因分别在reason列给出，完整计数不丢弃。
5. TEM四格满足20者仅Patient_2；TEFF无人满足；全CD8仅Patient_2满足。3患者不满足旧六配对推断资格，任何基因数或细胞数均不能补足N。
6. 未提供IFN程序分数、NES、P/q、CI不是数值0，而是本次未设计/未运行的推断。未知生物机制不填入结果。
''')
 write('README.md','''# GSE159677 AB组织三问题

[总览](INDEX.html) · [结果](reports/RESULTS.md) · [方法](reports/METHODS.md)

完成限定描述后停止。现有任务目录禁止重复label/describe；后续复用小表。主脚本prepare→label→describe，verify独立算术核验，deliver render/report仅图文。每阶段有防覆盖与回执。

原AB阈值不变，patient_unit合并组织。D_raw_nonempty为低数量也保留的原始算术；D_existing_ge20保留旧>=20资格。空组NA。N=3不符合旧六配对推断要求，无新IFN评分、显著性检验或模型。
''')
 def ht(d):return d.to_html(index=False,border=0,na_rep='NA',float_format=lambda x:f'{x:.5g}')
 body=f'''<header><p>GSE159677 · 探索性患者描述 · v1 / 2026-10-20</p><h1>固定候选状态与组织情境</h1><p>3患者 · 6,450 CD8 · 一次冻结ABCU迁移</p></header><aside><b>结论边界</b><p>AB比例两升一降；TEM/TEFF状态内比较受候选数量限制。旧≥20描述资格下仅患者2的TEM四格可评价，不能声称稳定三患者机制。</p></aside><nav><a href="reports/RESULTS.md">完整结果</a><a href="reports/METHODS.md">方法</a><a href="tables/ABCU_cell_labels.csv">ABCU标签</a><a href="tables/METHOD_REUSE_AND_CHANGES.csv">改动清单</a><a href="receipts/VERIFICATION.json">核验</a></nav><h2>Q1：比例与三对差值</h2>{ht(q1)}<img src="figures/Q1_AB_proportion_pairs.png" alt="三个患者AB比例PA AC配对"><h2>先看四格覆盖</h2>{ht(four)}<img src="figures/Q3_four_cell_coverage.png" alt="四格细胞数与旧20描述资格"><p>空格不能当零表达。原始非空算术与旧资格结果均交付；低数量不取得统计资格，N始终为3。</p><h2>Q2：AB、CU内的组织表达变化</h2>{ht(q2t)}<p>表为gamma200均值的原始方向计数，不是程序评分或显著项。AB患者1/3的PA仅3/9细胞；请同时读取原资格列。</p><h2>Q3：状态差异的组织依赖描述</h2>{ht(q3t)}<p>D=(AB−CU)_AC−(AB−CU)_PA，逐基因逐患者。TEM/TEFF为作者粗标签；全CD8仅背景。患者1 TEFF因两组织无AB而D为NA。</p>'''
 for q in ['Q2','Q3']:
  for metric in ['median','mean']:
   body+=f'<h3>{q} 全部224成员：{metric}</h3><p><a href="figures/{q}_all224_raw_{metric}.pdf">完整4页PDF</a>；*标记低于旧20资格，仅原始描述。灰色为NA。</p>'
   for page in range(1,5):body+=f'<details><summary>第{page}/4页</summary><img loading="lazy" src="figures/{q}_all224_raw_{metric}_page{page}.png" alt="{q} {metric}第{page}页"></details>'
 body+='''<h2>完整表与追溯</h2><p><a href="tables/Q1_tissue_proportions.csv">Q1六组织计数比例</a> · <a href="tables/Q2_within_arm_tissue_pairs.csv">Q2完整配对</a> · <a href="tables/Q3_patient_gene_four_cells.csv">Q3完整四格</a> · <a href="tables/group_member_expression.csv">全部组表达</a> · <a href="tables/set_coverage_by_group.csv">集合覆盖</a> · <a href="tables/patient_thresholds.csv">患者阈值</a> · <a href="tables/gene_z_reference.csv">z参考</a> · <a href="inputs/RUN_CONFIG.json">运行配置</a></p><p>缺失：MARCHF1/WARS1缺同名行、SOD2多行。未重读RDS、未新增IFN评分/模型/P/q，第三步与EF保持封存。交付后停止。</p>'''
 style='body{max-width:1150px;margin:40px auto;padding:0 24px;font:16px/1.65 system-ui,"Microsoft YaHei",sans-serif;color:#19384c;background:#fcfdfd}h1{font-size:34px}h2{margin-top:34px;border-bottom:1px solid #ccd9e2}aside{background:#fff1d9;padding:16px 22px;border-left:5px solid #c48a29}nav{display:flex;gap:20px;flex-wrap:wrap;margin:20px 0}a{color:#086c93}table{font-size:12px;border-collapse:collapse;display:block;overflow:auto}th,td{padding:7px 10px;border-bottom:1px solid #dae3e9;white-space:nowrap}th{background:#eaf1f4}img{max-width:100%;height:auto;margin:15px 0}details{margin:12px 0}summary{cursor:pointer;font-weight:600}'
 write('INDEX.html','<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GSE159677 AB组织三问题</title><style>'+style+'</style><body>'+body+'</body></html>')
 for p in Path(__file__).parent.glob('HUMAN_GSE159677_AB_TISSUE_01*'):
  if p.is_file() and p.suffix=='.py':shutil.copy2(p,OUT/'code'/p.name)
 print('REPORT COMPLETE')
if __name__=='__main__':{'render':render,'report':report}[sys.argv[1]]()
