"""Publication-style figures and offline HTML from frozen exported outputs only."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import sys,json,html,hashlib,shutil
ROOT=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages')]
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
R=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1';T=R/'tables';F=R/'figures'
g=pd.read_csv(T/'all_tested_gene_effects.csv');p=pd.read_csv(T/'all41_programs.csv');d=pd.read_csv(T/'patient_depth_diagnostics.csv');lib=pd.read_csv(T/'library_QC.csv')
delta=pd.read_csv(T/'patient_deltas_all_tested.csv').set_index('feature_id')
prot=pd.read_csv(R/'inputs/existing_AB_protein_key_contrasts.csv')
qc=json.loads((R/'receipts/arithmetic_QC.json').read_text(encoding='utf-8'));assert qc['status']=='PASS'
A='#146c94';B='#c65c35';GRAY='#a5aab2'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','svg.fonttype':'none','pdf.fonttype':42})
footer='GSE314596 | frozen cluster6 | patient unit: n=16, A671/B215 | edgeR 4.8.2 / fgsea 1.36.2 | 2026-10-17'
figure_paths=[]
def save(fig,name,note=footer):
 fig.text(.02,.012,note,fontsize=8,color='#4d5665')
 for ext in ['png','svg','pdf']:fig.savefig(F/(name+'.'+ext),dpi=170,bbox_inches='tight',facecolor='white')
 figure_paths.append(name);plt.close(fig)
def fmt(x):return 'NA' if pd.isna(x) else f'{x:.4g}'
def title(fig,t,sub):fig.suptitle(t,fontsize=18,x=.02,ha='left',y=.995);fig.text(.02,.995-.50/fig.get_figheight(),sub,fontsize=10,color='#4d5665')
def draw():
 fig,axes=plt.subplots(2,2,figsize=(14,10));fig.subplots_adjust(top=.89,bottom=.10,hspace=.5,wspace=.32)
 title(fig,'01 | Coverage and depth','Eligibility fixed at A and B >=5 cells per patient; no alternative thresholds fitted.')
 y=np.arange(len(d));axes[0,0].barh(y-.18,d.A_cells,.34,color=A,label='A');axes[0,0].barh(y+.18,d.B_cells,.34,color=B,label='B')
 axes[0,0].set_yticks(y,d.patient_unit,fontsize=8);axes[0,0].invert_yaxis();axes[0,0].set_xlabel('Cells per pseudobulk library');axes[0,0].legend(frameon=False);axes[0,0].set_title('Sixteen paired patients')
 axes[0,1].scatter(d.log2_A_B_cells,d.log2_A_B_total_UMI,s=48,color=A)
 axes[0,1].axhline(0,color=GRAY,lw=.8);axes[0,1].axvline(0,color=GRAY,lw=.8);axes[0,1].set(xlabel='log2(A / B cell count)',ylabel='log2(A / B total UMI)',title='Library size and cell-count imbalance')
 for _,r in d.iterrows():
  a=lib[(lib.patient_unit==r.patient_unit)&(lib.group=='A')].iloc[0];b=lib[(lib.patient_unit==r.patient_unit)&(lib.group=='B')].iloc[0]
  axes[1,0].plot([0,1],[b.median_cell_full_gene_UMI,a.median_cell_full_gene_UMI],color='#b8bdc7',lw=1)
  axes[1,0].scatter([0,1],[b.median_cell_full_gene_UMI,a.median_cell_full_gene_UMI],c=[B,A],s=25,zorder=3)
 axes[1,0].set_xticks([0,1],['B','A']);axes[1,0].set(ylabel='Median UMI per cell',title='A has higher median cell UMI in 15/16 patients')
 axes[1,1].axis('off');axes[1,1].text(0,.98,'33,538 input genes\n539 pass the original expression filter\n9 expressed definition markers excluded\n530 non-definition genes tested\n\nGene BH: all 530 tests\nProgram BH: all 32 evaluable sets\n9/41 sets retain NA (coverage <5)\n\nNo matched-depth refit or causal depth correction.',va='top',fontsize=13,linespacing=1.6)
 save(fig,'01_coverage_depth')
 fig,axes=plt.subplots(1,2,figsize=(14,7));fig.subplots_adjust(top=.86,bottom=.15,wspace=.40)
 title(fig,'02 | A versus B: non-definition RNA effects','All 530 tested genes retained; effect = log2(A/B), paired patient design, BH across the full test universe.')
 colors=np.where(g.q_BH_all<.05,np.where(g.logFC>0,A,B),'#c2c6cc');axes[0].scatter(g.logFC,-np.log10(g.q_BH_all),c=colors,s=22,alpha=.8)
 axes[0].axhline(-np.log10(.05),ls='--',color='#666',lw=.8);axes[0].axvline(0,color='#777',lw=.8)
 labels=['CST7','CCL4','GZMA','SRGN','CD99','CREM','NOSIP','RPS11','RPS8']
 for i,gene in enumerate(labels):
  r=g[g.feature_id==gene].iloc[0];axes[0].annotate(gene,(r.logFC,-np.log10(r.q_BH_all)),xytext=({'CREM':(-40,32),'CD99':(24,14),'RPS8':(8,12),'RPS11':(8,20)}.get(gene,(6,9+(i%3)*8))),textcoords='offset points',fontsize=8,arrowprops={'arrowstyle':'-','lw':.45,'color':'#777'})
 axes[0].set(xlabel='log2 fold change: A minus B',ylabel='-log10(BH q)',title='75 significant: 35 A higher / 40 A lower')
 top=g.sort_values(['q_BH_all','feature_id']).head(20).sort_values('logFC');yy=np.arange(len(top));axes[1].barh(yy,top.logFC,color=np.where(top.logFC>0,A,B));axes[1].set_yticks(yy,top.feature_id);axes[1].axvline(0,color='#777',lw=.8)
 axes[1].set(xlabel='log2 fold change: A minus B',title='Top 20 by q; labels show patient sign agreement')
 for j,(_,r) in enumerate(top.iterrows()):axes[1].text(axes[1].get_xlim()[1],j,f'{int(r.n_patients_model_direction)}/16',ha='left',va='center',fontsize=8)
 save(fig,'02_gene_effects')
 fig,ax=plt.subplots(figsize=(15,18));fig.subplots_adjust(left=.40,right=.80,top=.94,bottom=.055)
 title(fig,'03 | All 41 frozen programs','NES >0: A higher; NES <0: B higher. Membership names are not cell-type calls. All evaluable sets share one BH family.')
 yy=np.arange(len(p));v=p.NES.fillna(0);colors=[(A if r.NES>0 else B) if r.q_BH_all<.05 else '#b4bac2' for _,r in p.iterrows()]
 ax.barh(yy,v,color=colors,height=.67);ax.set_yticks(yy,p.pathway.str.strip(),fontsize=9);ax.invert_yaxis();ax.axvline(0,color='#777',lw=.8);ax.set_xlim(-2.5,2.5);ax.set_xlabel('Normalized enrichment score (NES)')
 for j,(_,r) in enumerate(p.iterrows()):
  if not r.eligible:ax.text(0,j,'NA: fewer than 5 ranked genes',va='center',fontsize=8,color='#777')
  ax.text(2.65,j,f'n={int(r["size"]):2d}   q={fmt(r.q_BH_all)}',va='center',fontsize=9,clip_on=False)
 save(fig,'03_all41_programs')
 top=g.sort_values(['q_BH_all','feature_id']).head(20);mat=delta.loc[top.feature_id,d.patient_unit].to_numpy()
 fig,ax=plt.subplots(figsize=(14,9));fig.subplots_adjust(left=.13,right=.84,top=.87,bottom=.23)
 title(fig,'04 | Patient-level direction diagnostics','Top 20 by full-background q; values are A minus B TMM logCPM (prior count 2), not fitted gene logFC.')
 im=ax.imshow(mat,aspect='auto',cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-2,vcenter=0,vmax=2));ax.set_yticks(range(20),top.feature_id);ax.set_xticks(range(16),d.patient_unit,rotation=65,ha='right',fontsize=8)
 for i in range(20):
  for j in range(16):ax.text(j,i,'+' if mat[i,j]>0 else '−',ha='center',va='center',fontsize=8,color='white' if abs(mat[i,j])>1.1 else '#333')
 cb=fig.colorbar(im,ax=ax,shrink=.65,pad=.03);cb.set_label('A − B logCPM; color limits ±2')
 save(fig,'04_patient_directions')
 fig,axes=plt.subplots(1,2,figsize=(13,5.5));fig.subplots_adjust(left=.12,right=.97,top=.80,bottom=.23,wspace=.55)
 title(fig,'05 | Existing protein evidence (reused only)','Historical ADT contrasts use 26 patients in each scope; the new RNA analysis uses 16. No protein model was rerun.')
 for ax,scope in zip(axes,['full_cd8','cluster6']):
  z=prot[prot.scope==scope].copy();ys=np.arange(len(z));xx=z.mean_diff.to_numpy()
  ax.errorbar(xx,ys,xerr=np.vstack([xx-z.CI_low,z.CI_high-xx]),fmt='o',color=A,capsize=4);ax.axvline(0,color='#777',lw=.8);ax.set_yticks(ys,z.feature.str.replace('ADT_CLR_','',regex=False));ax.invert_yaxis();ax.set(xlabel='Patient-equal mean CLR difference: A − B',title=('Full frozen CD8' if scope=='full_cd8' else 'Frozen cluster6')+' | n=26')
  for i,(_,row) in enumerate(z.iterrows()):ax.annotate('q='+fmt(row.p_BH),(row.CI_high,i),xytext=(6,0),textcoords='offset points',va='center',fontsize=8)
 save(fig,'05_existing_protein',note='Source: HUMAN_GSE314596_ADT_RNA_01_v1/tables/AB_protein_key_contrasts.csv | original paired contrasts/95% CI/BH retained | 2026-10-17')
def table(df,cols=None):
 d=df[cols].copy() if cols else df.copy()
 return d.to_html(index=False,classes='data',border=0,float_format=lambda x:f'{x:.6g}',na_rep='NA',escape=True)
def report():
 sig=p[p.q_BH_all<.05];new=g[(~g.old853)&(g.q_BH_all<.05)];med=2**d.log2_A_B_median_cell_UMI.median()
 md=f'''# GSE314596 cluster6：A−B配对RNA结果

2026-10-17｜**已验证：正式分析一次完成；878项独立算术路径检查通过。** 核验由同一执行者使用Python完成，不称外部独立审计。

## 结果及解释

冻结cluster6共1435细胞；原全入口A/B标签不变。每患者A/B各≥5得到16对患者，A671/B215，32个新聚合文库；与计划名单及计数完全一致。26人完整覆盖表保留，未更换门槛。全入口13330细胞、33538基因原始计数读取一次，前后SHA256一致。

539基因通过原表达过滤；其中9个属于冻结25 marker，因此**530个非定义基因进入主检验及统一BH**。其余16个冻结marker本身未通过表达过滤；全部25均未参与差异检验或GSEA排序。75个基因q<0.05：A较高35个，A较低40个。35/40是模型方向，75项的患者同向数为10–15/16，中位13/16；不意味着每位患者都能被清楚分开。

主要差异：CST7 log2FC −1.761、q0.000586；GZMA −1.505、q0.002930；CCL4 −2.184、q0.002930，均15/16患者同向。RPS8 +0.242、q0.005421（14/16）；LDHB +0.364、q0.009728（15/16）。方向均为A−B，logFC不是患者差值的简单平均。

固定41集合中32可评、9项因交集不足5基因保留NA；对全部32有限P统一BH。6项q<0.05：

|程序|覆盖基因|NES（A−B）|P|全32项BH q|
|---|---:|---:|---:|---:|
'''
 for _,r in sig.iterrows():md+=f'|{r.pathway.strip()}|{int(r["size"])}|{r.NES:.6f}|{r.pval:.6g}|{r.q_BH_all:.6g}|\n'
 md+='''
A的MYC相关转录程序较高，leading edge包含HNRNPU、NPM1、PABPC1及多种核糖体/翻译相关成员；这只是程序层面的表达富集，不能推成实际增殖、自我更新或干细胞功能增强。A的效应记忆、细胞毒及TNF/NF-κB相关程序较低。CD8.EM、细胞毒、NKT、MAIT命名集合存在共享成员，尤其CCL4等；6项不是6种独立机制，也不是将这些细胞重新标为NKT/MAIT。

Tpex相关集合NES −1.425624、q0.174392；Central.memory NES −1.310320、q0.247041；IFN-γ响应NES −1.672989、q0.056033，均未过本轮BH阈值。不能以接近阈值或程序名称赋予身份；NA程序不等于没有相应功能。

**完整搜索背景新增了36个旧853之外的可检验基因，其中4个获本轮BH支持：**

|基因|log2FC A−B|全530项BH q|患者同向数|
|---|---:|---:|---:|
'''
 for _,r in new.iterrows():md+=f'|{r.feature_id}|{r.logFC:.6f}|{r.q_BH_all:.6g}|{int(r.n_patients_model_direction)}/16|\n'
 md+=f'''
这些是旧报告池之外的探索性结果，不自动构成新的生物学机制。原853中494项在本轮可评；固定19中11项可评、7项q<0.05，8项低表达保留NA。853和19只作预定义注记，均引用同一530背景q，没有另算小家族BH。

## 深度与蛋白边界

A/B患者细胞数中位分别30/9，B最少5个、最多52个。15/16患者A的单细胞中位UMI较高，患者A/B中位UMI比的中位约{med:.3f}。TMM及文库offset处理相对文库规模，不能据此声称所有深度、检出和群内组成影响都已消除。全530项的患者差值与细胞数/UMI/检出基因差异的Spearman相关只作描述、无新P值；例如NPM1差值与中位单细胞UMI差异rho0.435，CST7 −0.338，FAM177A1 +0.506。未实施深度匹配重算或其他阈值敏感性，不能宣称结果独立于深度。

只并列引用旧蛋白结果：cluster6患者等权A−B PD1 −0.334245，95%CI[−0.614593,−0.053898]，原q0.039246；CD95 −0.375552，CI[−0.596460,−0.154644]，原q0.004223；CD127 +0.180176，CI跨0，原q0.083696；CD38 CI跨0。旧蛋白使用26位患者，本轮RNA16位，不能当作同16人联合模型。全CD8与cluster6结果分开保留，未新算蛋白。原蛋白q沿用旧检验家族，不能与本轮RNA q视作同一校正家族。

## 本轮能支持什么

支持在冻结cluster6内保留A/B为探索性转录异质性分层：差异超过被排除的直接定义marker，核心效应/细胞毒方向在多数患者一致，并有MYC相关程序差异。但同RNA标签选择的共表达关联、宽群内连续梯度、细胞数和深度不平衡仍在；75个差异基因不证明两类离散细胞。正文可仍以A+B跨队列证据为主，将A/B作为有患者配对支持的补充分层。

**待验证：**能否在更精细、独立定义的naive/Tcm/近期活化背景中保留超出既有记忆—效应梯度的增量，是否跨队列复现、具有功能意义。此轮不单独证明新细胞类型、Tpex身份、干性、自我更新、临床关联或疾病因果。

**计划：**仅提交统筹审阅；没有自动启动下一阶段、其他阈值、临床、蛋白、拟时序、TCR或ATAC。

## 方法与最小适配

- 原始计数新聚合为患者×A/B；不拆旧A+B汇总值，冻结标签不重算。
- 原filterByExpr：min.count10、min.total.count15、large.n10、min.prop0.7；16对对应所需文库数14.2，整数观察至少15。过滤只运行一次。
- 直接加载原fit_base/qlfit函数；~patient_unit+candidate_status等价于~patient+group，B为reference、A为candidate。设计秩17、残差自由度15。沿用原TMM、robust QL、legacy=FALSE、dispersion=NULL、abundance.trend及winsor(.05,.10)、原top.proportion计算。
- 保留原表达过滤后539基因的TMM/拟合背景，包括9个可表达定义marker；仅从检验和GSEA排序排除冻结25 marker。此举保持原拟合方法，差异检验的推断家族是530个完整非定义可检验基因。
- 必要适配为新分组/患者/文库、新表达可检验背景及BH家族；旧853固定提取与BH接口被完整530检验代替。未修改edgeR核心算法。
- 固定41集合；全部530非定义logFC排序，无P/FC截断；并列按本队列原始feature ID（符号）排序。fgseaSimple1.36.2，seed25390341、nperm10000、minSize5/maxSize500、scoreType std、gseaParam1、SerialParam；本轮全部32可评集合BH，未沿用旧17主family。
- 实际R4.5.3、edgeR4.8.2、limma3.66.0、statmod1.5.2、Matrix1.7.4、BiocParallel1.44.0；完整sessionInfo和环境路径另存。复用服务器环境，没有升级共享依赖。
- 1worker×1内部线程，8GiB上限；一次主模型，无并行收益。正式进程退出0，约9秒，峰值RSS约967MiB。统计运行与本地核验/绘图资源分开记录。

## 验证与可追溯性

实际环境先通过12项合成预检，未读取研究对象；正式24项执行检查全部通过。独立Python算术路径878项PASS，包括新患者筛选、完整过滤、独立TMM计算、8480个患者差值、BH、GSEA集合覆盖及ES、深度相关、原文件哈希。没有重拟合edgeR或重跑置换；P和NES保留冻结软件输出。核验由同一执行者完成，不称外部独立审计。

首次DNS失败按规则60秒后仅重试一次成功；患者级上传被审批拒绝且未执行，随后核对8项服务器既有输入同hash，改为仅传代码、服务器内复用数据，未上传患者记录。BOM解析、准备顺序、payload缩进、Windows JSON编码问题均保留失败与修复记录，未改变科学阈值或重复主模型。详见PREPARATION_LOG.md。

## 实际读取及交付

- 本轮授权：../AUTHORIZATION.md；冻结方案：../inputs/approved_plan.md。
- 细胞/定义/853注记/41集合：原analysis01/inputs对应文件，来源路径及SHA见../receipts/source_manifest.json。
- 全计数来源及SHA：../inputs/counts_source_receipt.json；实际服务器路径见../inputs/config.json。
- 全部基因：../tables/all_tested_gene_effects.csv；33538行过滤台账：../tables/all33538_filter_ledger.csv。
- 全41程序：../tables/all41_programs.csv；成员、leading edge、完整排序均在tables。
- 32文库原始计数：../tables/all33538_pseudobulk_counts.csv.gz；逐患者logCPM/差值、方向、深度、模型设计矩阵完整保存。
- 模型与聚合对象：../model_artifact.rds、../pseudobulk.rds（本任务新产物，不覆盖冻结对象）。
- 双击../INDEX.html离线查看；图件为同源PNG/SVG/PDF，全部表格可下载。无外部网络依赖。
'''
 (R/'reports/RESULTS.md').write_text(md,encoding='utf-8')
 summary='''# 简明结果

已验证：16患者、A671/B215；530非定义基因检验，75项BH显著（A高35/A低40）。41程序中32可评，6项BH显著；A的MYC程序较高，效应记忆/细胞毒/TNF-NFκB程序较低。Tpex未获支持。旧853之外36项可检验、4项显著，均探索性。

关键限制：A/B细胞数中位30/9；15/16患者A中位UMI较高。6项程序有共享成员；旧蛋白n26与新RNAn16不同。支持A/B作为探索性异质性分层，不证明新细胞身份、干性或疾病因果。

一次主模型与一次GSEA；12合成、24执行、878算术检查PASS。完整结果见RESULTS.md；双击../INDEX.html。待统筹审阅，不自动启动下游。
'''
 (R/'reports/BRIEF.md').write_text(summary,encoding='utf-8')
 cards='<div class="cards">'+''.join(f'<div class="card"><b>{a}</b><span>{b}</span></div>' for a,b in [('16','配对患者'),('671 / 215','A / B细胞'),('75 / 530','BH显著 / 可检验基因'),('6 / 32','BH显著 / 可评程序')])+'</div>'
 gene_cols=['feature_id','logFC','PValue','q_BH_all','n_patients_model_direction','old853','fixed19']
 prog_cols=['pathway','defined_size','size','coverage','NES','pval','q_BH_all','leading_edge']
 assets=''.join(f'<section><h2>{html.escape(name)}</h2><img src="figures/{name}.svg" alt="{name}"><p><a href="figures/{name}.png">PNG</a> · <a href="figures/{name}.svg">SVG</a> · <a href="figures/{name}.pdf">PDF</a></p></section>' for name in figure_paths)
 downloads=''.join(f'<li><a href="tables/{html.escape(q.name)}">{html.escape(q.name)}</a></li>' for q in sorted(T.iterdir()) if q.is_file())
 page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>GSE314596 A−B RNA | 患者配对分析</title><style>
body{margin:0;background:#f2f5f8;color:#172633;font:16px/1.65 "Microsoft YaHei",Arial,sans-serif}main{max-width:1280px;margin:auto;padding:40px 24px}h1{font-size:34px;line-height:1.3;margin:12px 0}h2{font-size:23px;margin-top:0}.tag{color:#146c94;letter-spacing:2px;font-weight:700}.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:15px;margin:25px 0}.card,section{background:white;border:1px solid #dfe6ed;border-radius:12px;padding:24px}.card b{font-size:31px;display:block;color:#146c94}.card span{color:#5d6978}section{margin:22px 0}img{width:100%;height:auto}a{color:#146c94}.note{background:#fff4df;border-left:4px solid #c48a26;padding:17px 22px}.data{border-collapse:collapse;width:100%;font:13px/1.5 Arial,sans-serif}.data th,.data td{padding:9px 11px;border-bottom:1px solid #e3e8ed;text-align:left;white-space:nowrap}.data th{position:sticky;top:0;background:#eaf1f6}.scroll{overflow:auto;max-height:650px}input{padding:10px;width:320px;max-width:90%;border:1px solid #bbc7d1;border-radius:6px;margin-bottom:14px}.muted{color:#5d6978;font-size:14px}.good{color:#176840}pre{white-space:pre-wrap;overflow-wrap:anywhere;font:14px/1.8 "Microsoft YaHei",sans-serif}details summary{cursor:pointer;font-weight:700}footer{color:#647280;font-size:13px;padding:20px 0}@media(max-width:750px){.cards{grid-template-columns:repeat(2,1fr)}main{padding:20px 12px}h1{font-size:27px}section{padding:16px}}
</style><main><div class="tag">GSE314596 · FROZEN CLUSTER6 · 2026-10-17</div><h1>A与B的主要转录差异在多数患者方向一致，<br>仍需保留记忆—效应梯度与深度限制</h1><p>HUMAN-GSE314596-A-VS-B-RNA-01｜新患者×A/B聚合；固定标签不变；一次配对主模型。</p>'''+cards+'''
<div class="note"><b>本轮回答A/B是否值得拆分描述。</b>结果支持探索性分层，不单独证明新细胞类型、Tpex身份、干性或疾病因果。正文可继续以A+B跨队列证据为主。所有不显著与不可评结果均保留。</div>
<section><h2>主要读数</h2><p>A较低：CST7、GZMA、CCL4，各15/16患者同向；A较高：MYC相关程序（NES 1.955，q=0.00903），leading edge含多种核糖体/翻译相关成员。Tpex集合q=0.174，未获支持。</p><p>六项显著程序有共享成员，不能视作六条独立机制；NKT/MAIT命名集合不构成重新注释细胞的证据。15/16患者A单细胞中位UMI更高，未做新的深度匹配模型。</p><p class="good">已完成：12项合成预检 · 24项执行检查 · 878项算术核验。核验为同一执行者的独立计算路径。</p><p><a href="reports/BRIEF.md">简明结果</a> · <a href="reports/RESULTS.md">完整方法及解释</a> · <a href="AUTHORIZATION.md">授权</a> · <a href="receipts/arithmetic_checks.csv">核验明细</a></p></section>'''+assets+'''
<section><h2>全部530基因：完整背景BH</h2><p>按q显示；旧853/19仅作注记。患者同向数为描述，不是另一个显著性检验。</p><input placeholder="筛选基因或表内文字…" oninput="filterRows(this,'genes')"><div class="scroll" id="genes">'''+table(g.sort_values(['q_BH_all','feature_id']),gene_cols)+'''</div></section>
<section><h2>全部41程序与leading edge</h2><p>9项覆盖不足保留NA；全部32可检验集合统一BH。</p><input placeholder="筛选程序或成员…" oninput="filterRows(this,'programs')"><div class="scroll" id="programs">'''+table(p,prog_cols)+'''</div></section>
<section><h2>完整交付与可追溯记录</h2><details><summary>完整报告（离线内嵌）</summary><pre>'''+html.escape(md)+'''</pre></details><details><summary>全部表格下载</summary><ul>'''+downloads+'''</ul></details><p><a href="receipts/source_manifest.json">来源SHA</a> · <a href="receipts/arithmetic_QC.json">算术核验边界</a> · <a href="reports/PREPARATION_LOG.md">失败及修复记录</a> · <a href="logs/main_sessionInfo.txt">实际R环境</a></p></section><footer>Source: GSE314596 frozen RNA entry, paired patient pseudobulk. edgeR 4.8.2 / fgsea 1.36.2. HTML离线文件，无外部字体、脚本、统计请求或上传。</footer></main><script>function filterRows(input,id){const q=input.value.toLowerCase();document.querySelectorAll('#'+id+' tbody tr').forEach(r=>r.hidden=!r.textContent.toLowerCase().includes(q));}</script></html>'''
 (R/'INDEX.html').write_text(page,encoding='utf-8')
 (R/'README.md').write_text('''# HUMAN-GSE314596-A-VS-B-RNA-01

正式一次统计完成；878项算术核验PASS。双击[INDEX.html](INDEX.html)查看图表、全基因/程序及完整报告。

- [简明结果](reports/BRIEF.md)；[完整证据报告](reports/RESULTS.md)
- [完整基因表](tables/all_tested_gene_effects.csv)；[全41程序](tables/all41_programs.csv)
- [授权](AUTHORIZATION.md)；[环境及修复记录](reports/PREPARATION_LOG.md)

本次新结果目录独立，原对象/标签/旧结果不改。完整来源、脚本、参数、执行日志与回执保留。
''',encoding='utf-8')
 for pth in [Path(__file__),ROOT/'scripts/governance/g314596_ab_rna01_verify.py']:shutil.copy2(pth,R/'code'/pth.name)
 print('REPORT_AND_5_FIGURES_CREATED',R/'INDEX.html')
if __name__=='__main__':draw();report()
