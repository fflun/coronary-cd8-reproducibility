from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,shutil,datetime,fitz
root=Path('C:/Users/CYZ20/Documents/单细胞测序');run=root/'results/HUMAN_CD8_ADT_CAI_02_v1';td=run/'tables';src=run/'sources';base=Path(__file__).parent
c=json.loads((run/'config.json').read_text(encoding='utf-8'));cells=pd.read_csv(td/'cell_values_scores.csv.gz');labels=pd.read_csv(td/'cell_labels_all_schemes.csv.gz');th=pd.read_csv(td/'thresholds_qualified.csv');gate=pd.read_csv(td/'patient_gates.csv');st=pd.read_csv(td/'cell_Wilcoxon_all_comparisons.csv');pt=pd.read_csv(td/'patient_paired_t_all_comparisons.csv');check=json.loads((run/'verification.json').read_text())
def md(df):
 def fmt(x):
  if pd.isna(x):return 'NA'
  if isinstance(x,(float,np.floating)):return f'{x:.6g}'
  return str(x).replace('|',' / ')
 return '| '+' | '.join(map(str,df.columns))+' |\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('| '+' | '.join(fmt(x) for x in row)+' |' for row in df.itertuples(index=False,name=None))
programs=dict(c['old_programs']);programs.update({'D_'+k:v for k,v in c['discovery_programs'].items()})
rows=[]
for p,g in programs.items():
 for n in g:rows.append(dict(program=p,gene=n,overlaps_gate_RNA=n in ['PDCD1','IL7R'],source='original GSE253902 specification' if p in c['old_programs'] else 'frozen GSE253903 discovery / PAGA input definition'))
pd.DataFrame(rows).to_csv(td/'frozen_program_definitions.csv',index=False)
pd.DataFrame([dict(feature_set='A_B_shared_MEM4',gene=g,role='original candidate rule; not a separately validated A or B signature') for g in ['TCF7','LEF1','CCR7','IL7R']]+[dict(feature_set='A_B_shared_TERM2',gene=g,role='original candidate rule; not a separately validated A or B signature') for g in ['GZMB','FGFBP2']]).to_csv(td/'A_B_original_rule_features.csv',index=False)
aliases={'PD1low_CD127low':'TEFF-like gate only','PD1low_CD127high':'TMEM-like gate only','PD1int_CD127low':'TPINT-like gate only','PD1int_CD127high':'EXTRA_UNMAPPED','PD1high_CD127low':'TEX-like gate only','PD1high_CD127high':'TML-like gate only','UNRESOLVED':'UNRESOLVED'}
pd.DataFrame([dict(phenotype=k,Cai_display_analogy=v,identity_transfer=False) for k,v in aliases.items()]).to_csv(td/'Cai_gate_analogy_not_identity.csv',index=False)
# Auxiliary native transformations; analyses retain observed continuous CLR, not threshold-subtracted endpoints.
out=[]
for r in th.itertuples():
 if r.kind not in ['2SD','3SD','intersection']:continue
 d=cells[cells.patient==r.patient];v=d['ADT_CLR_'+r.marker].to_numpy();usable=bool(r.usable_model_gate)
 if r.method=='ThresholdR':trans=np.maximum(v-r.threshold_CLR_ln,0) if usable else np.full(len(v),np.nan);scale='CLR_ln_subtract_then_clip'
 else:trans=np.where(v/np.log(2)>r.threshold,v/np.log(2),0) if usable else np.full(len(v),np.nan);scale='CLR_log2_below_gate_zero_else_unchanged'
 for k,raw,t in zip(d.cell_key,v,trans):out.append(dict(cell_key=k,patient=r.patient,marker=r.marker,method=r.method,k=r.k,kind=r.kind,threshold_CLR_ln=r.threshold_CLR_ln,observed_CLR_ln=raw,transformed=t,transformed_scale=scale,usable_model_gate=usable,native_BIC_eligible=r.native_BIC_eligible))
pd.DataFrame(out).to_csv(td/'cell_ADT_threshold_transforms.csv.gz',index=False,compression='gzip')
diag=[]
for p in c['patients']:
 d=cells[cells.patient==p];fit=pd.read_csv(run/'patients'/p/'fit_population_CLR.csv.gz')
 for m in c['core_ADT']:
  diag.append(dict(patient=p,marker=m,n_target=len(d),ADT_zero_target=int((d['ADT_raw_'+m]==0).sum()),RNA_detected_target=int((d['RNA_raw_'+m]>0).sum()),n_background=len(fit),ADT_zero_background=int((fit[m]==0).sum())))
pd.DataFrame(diag).to_csv(td/'RNA_ADT_detection_and_zero_counts.csv',index=False)
for n in ['adt02_preflight.R','adt02_patient.R','adt02_launch.py','adt02_summarize.R','adt02_figures.R','adt02_freeze.py','adt02_finish_summary.py','adt02_verify.py','adt02_deliver.py','adt02_server_probe.py','adt02_server_probe2.py','adt02_install.R','adt02_fix_layout.py']:
 shutil.copy2(base/n,run/'scripts'/n)
for rel in ['reports/tasks/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_program_specification_v1a.json','scripts/atlas/HUMAN_GSE253903_PhaseCD_v1.py','results/HUMAN_CD8_PAGA_DPT_01_v1/inputs/config.json']:
 p=root/rel;shutil.copy2(p,src/('frozen_'+p.name))
shutil.copy2(base/'ADT_CAI_02_runtime/logs/dependency_install.log',run/'logs/local_private_dependency_install.log') if (base/'ADT_CAI_02_runtime/logs/dependency_install.log').exists() else None
# Visual revision-only QA; no repeated scientific tests.
for n,idx in [('01_all_thresholds_on_PD1_CD127.pdf',0),('04_Cai_style_four_ADT_and_paired_RNA.pdf',7)]:
 doc=fitz.open(run/'figures'/n);doc[idx].get_pixmap(matrix=fitz.Matrix(1.2,1.2)).save(run/'checks'/(Path(n).stem+'_QA.png'))
primary=gate[gate.scheme=='TR_primary'][['patient','n_target','PD1_lower','PD1_upper','CD127_gate','upper_rule']]
cnt=pd.read_csv(td/'patient_counts_zero_complete.csv');primary_counts=cnt[(cnt.scheme=='TR_primary')&(cnt.grouping=='three_level6')].pivot(index='patient',columns='phenotype',values='n').reindex(c['patients']).reset_index()
features=['ADT_CLR_CD38','ADT_CLR_CD95','RNA_log_CD38','RNA_log_CD95','D_memory_progenitor_associated','D_cytotoxic','D_exhaustion_associated','D_Tpex']
contrast=pt[(pt.scheme=='TR_primary')&(pt.grouping=='three_level6')&(pt.group1=='PD1int_CD127low')&(pt.group2=='PD1high_CD127low')&pt.feature.isin(features)].copy()
contrast['direction_pos/neg/evaluable']=contrast.apply(lambda r:f'{r.n_positive}/{r.n_negative}/{r.n_evaluable}',axis=1)
contrast=contrast[['feature','paired_mean_diff','CI_low','CI_high','p','p_BH','direction_pos/neg/evaluable']]
diff=pd.read_csv(td/'scheme_disagreement.csv');diff=diff[(diff.scheme2=='TR_primary')&(diff.grouping=='three_level6')][['scheme1','n_both_resolved','n_unresolved_either','n_different','disagreement_fraction']]
coverage=pd.read_csv(td/'program_coverage.csv').groupby('program').agg(defined=('defined','max'),measured_min=('measured','min'),patients_evaluable=('eligible','sum')).reset_index()
pd.DataFrame(contrast).to_csv(td/'primary_intlow_vs_highlow_focus.csv',index=False)
report=f'''# HUMAN-CD8-ADT-CAI-02：六患者实测蛋白与配对 RNA 探索交付

状态：**EXECUTION COMPLETE / INDEPENDENT QC PASS / EXPLORATORY WITH LIMITATIONS**。生成日期：2026-10-16。目标始终为 GSE253902 冻结 L_clear CD8 的 1,326 细胞、6 患者；没有把全体背景细胞改作目标，没有改冻结成员、NOMAM 标签或原主结果。

最重要的发现是：ThresholdR 主方案能产生全六患者的操作性分组；Vallejo 双峰方案同时支持 PD1/CD127 的仅 carotid_10，173/1326 细胞，其余 1153 明确保留未解决。这是此数据及本实现条件下的适用性差异，不能宣称两种方法完成了互相验证。主方案 PD1-int/CD127-low 对 PD1-high/CD127-low 的非定义性蛋白和相关 RNA 程序患者区间均跨零；本结果不确证 Tpex 或终末耗竭身份。

主方案六组合总数依次为：low/low 211、low/high 149、int/low 319、**int/high 166**、high/low 376、high/high 105。int/high 是真实额外组合，未并入文献五类。六患者的 upper PD1 均最终采用表达区中位数，属于操作性强弱分层，**没有独立双峰谷底支持 int/high 生物边界**。2SD 与主方案3SD导致244/1326（18.40%）三层标签变化，二分类变化166/1326（12.52%）。

## 输入、条码、层与执行位置

六患者目标数124、151、617、173、238、23，总和1326。逐患者重新读取原始合并RNA/ADT矩阵，核对36601 RNA特征、283 ADT、9个IsoCtrl、274非同型抗体；IgG_Fc_ADT仍属274。条码顺序、患者键、全RNA UMI、283抗体原始计数与冻结副本完全一致；274面板CLR重算一致，旧10轴评分重算最大差约5e-16。CD38来自完整ADT面板；CD95配对RNA为FAS；PD1为PDCD1，CD127为IL7R。不是只用四蛋白归一化。

表达层为 `ln(1 + raw / exp(mean(ln(1+raw))))`，分母每个细胞遍历274非同型抗体；RNA为`ln(1+10000*gene_count/full_RNA_UMI)`。全体26226发表配对细胞中26225 ADT非零进入患者内拟合；一个ADT全零细胞在目标之外。真实科学计算开始14:11 UTC；六患者均退出0，2 worker×1内部线程。

依用户更新先检查科研服务器：SSH成功，256可见核、load约32、可用内存约736GiB；私有R库有Seurat，但缺mixtools/foreach/AdaptGauss/mclust，既有coronary_Tcell项目树未发现本次配对表达输入，只发现GSE253902元数据。因此此次使用数据完整且合成预检已通过的本机，不向服务器重复启动。该判断限于已检查项目与用户R库，不宣称整台服务器没有别的环境。`logs/server_probe/`保留载荷、输出、时间和退出码；未改安全设置或使用GPU。

## 方法与适用限制

1. ThresholdR直接source固定官方R源码，commit `9b639507d76e5348afda9ff633ca6c652bbd01b3`，DESCRIPTION 0.1.0。自然CLR，官方非零过滤，Mclust G1/G2/G3 BIC；CD3/CD14/CD19/CD45RA固定参照，24个患者×参照均BIC2>BIC1。官方资格规则是BIC绝对相对变化及参照最小变化/3，不是简单选最优G。所有核心k2/k3候选都保留，`native_BIC_eligible`标出非原生资格的敏感性结果。[官方代码](https://github.com/MDMotlagh/ThresholdR/tree/9b639507d76e5348afda9ff633ca6c652bbd01b3)
2. normalmixEM参数seed42、epsilon0.01、maxit1000、maxrestarts10；官方fit_k包含最低均值成分SD的KDE匹配校正，不能将校正后SD称为原始最大似然SD。原始loglik/收敛记录不随SD校正而更新。48个核心k2/k3拟合均达到记录的收敛容差；这不等于模型真实或阴性群已验证。2SD是本项目敏感性，3SD是官方推荐k2主门；另保留k3、上下交点及middle+3SD。TR交点最终使用官方AdaptGauss返回的区间内根，独立解析根作核查。主方案按事先固定k2优先、有效且有原生资格；没有根据P值或组数选门。
3. Vallejo论文采用CLR/log2、已知阴性群或normalmixEM分解交点。本队列没有经验证的阴性细胞群，因此实际执行的是后者；9同型对照只作诊断，不能充当FMO。论文未完全指定此面板的CLR伪计数、零值和EM参数，本实现明确使用既有自然CLR/ln2、保留零、k2、seed42、epsilon1e-8、1000迭代/10重启。这是透明的方法迁移，不是逐字节原研究复现。[Vallejo方法](https://link.springer.com/article/10.1186/s12915-022-01382-4)
4. Vallejo共24核心拟合，11收敛、10有可用区间内交点；PD1 5/6、CD127 1/6、CD38 2/6、CD95 2/6可用。大量零与连续高斯混合的不匹配、退化及迭代上限均保留日志，不去零重跑、不扫参找可用门，也不把其失败解读成蛋白不存在。非收敛/无区间根的模型不用于标签。另输出全目标患者内PD1三分位+CD127中位数的相对方案，保留并列和零，不强迫每组等量。
5. 比较端点始终为观测CLR或配对RNA/冻结程序分数，避免门后截断改变检验端点。另交付逐细胞ThresholdR减门后clip、Vallejo门下置零门上保留log2值的辅助转换表。没有把RNA推算成蛋白；没有sciPENN，没有新的重模型。

所有门都只是模型支持的操作性门；全体混合谱系细胞拟合的成分与CD8内背景可能不同。参照BIC改善只支持多成分描述，不证明每个成分对应真实细胞类型或阴性群。高斯拟合不确定性没有传播到后续组间CI；条件于估计门的CI不能当作包括门选择不确定性的区间。

## 每患者主门与真实计数

{md(primary)}

{md(primary_counts)}

`patient_counts_zero_complete.csv`同时包含所有9方案、4象限/6组合及零细胞组；完整细胞标签23868行按cell_key关联1326行连续值。Cai类比名称只作图形对照，见`Cai_gate_analogy_not_identity.csv`，没有从感染研究向动脉组织转移细胞身份。[Cai原文](https://www.nature.com/articles/s41467-022-35281-7)

## 统计结果如何读

预先固定26端点（4实测ADT、4同细胞RNA、10旧轴、8发现集程序），9门控方案，每方案全部4象限6对及6组合15对：共4914个细胞检验和4914个患者检验。细胞层面为双侧非配对Wilcoxon ranksum、并列校正与连续性校正、exact=FALSE；4911可计算，3个同值/退化NA。真实n1/n2逐比较保留；这是忽略患者相关性的细胞级探索，不能当作6患者推断。

患者层面先取患者内每表型均值，再对配对差作t检验，最多6患者；4368可计算，n<2或零差异方差明确NA。报告方向X/evaluable、实际患者列表及细胞均值表的n。假设患者差近似正态，n小无法可靠检验该假设，极小表型组均值也会不稳定。CI为未做多重校正的95% t区间；P分别在全体有限细胞检验、全体有限患者检验内BH，未挑选“最好方案”。PD1/CD127的ADT差是定义内比较，不作生物学验证；PDCD1/IL7R及含它们的程序亦非完全独立佐证。

下表展示与“int是否可解释为前体”直接相关的一组对照：主方案int/low减high/low，实际细胞319对376，患者6/6。全部其他对照与P值已交付，不以此表替代全量。

{md(contrast)}

这里没有患者层面证据支持将两个PD1强度层分别命名为Tpex/终末耗竭。它也不能证明不存在相关细胞：操作性中位数边界、稀疏RNA、小患者数及方法不一致限制推断。PDCD1、IL7R、CD38、FAS RNA非零细胞数分别214、786、31、146；图中CD38/FAS中位数为零是实际稀疏性，非未测或强制置零，修订图保留全部非零点范围。

## RNA程序及A/B来源

旧10轴及NOMAM标签直接复用冻结值，并以原P_AB参考midrank规则独立复算。N=22、OM=8、AM=97、未分配=1199，未重分配。新增使用真实冻结发现集基因定义（memory、effector-memory、cytotoxic、exhaustion、cycling以及MYC/central-memory/Tpex），在本队列按既有P_AB midrank接口计算；未把PAGA原队列分数数值搬到本队列。每程序至少80%测到、至少3测到和3变异基因的既有资格规则全部满足。

{md(coverage)}

MYC缺4、central-memory缺2、Tpex缺2按缺失记录，不补0；`program_gene_coverage.csv`逐基因保存。所有定义、来源文件哈希、重叠/Jaccard和门定义RNA重叠均已交付。原A/B代码的共同MEM4为TCF7/LEF1/CCR7/IL7R，TERM2为GZMB/FGFBP2，并结合记忆/效应程序及患者阈值；没有找到独立冻结的A专属/B专属基因签名文件。因此不凭当前分组DE制造A/B签名，也不在新队列执行原A/B身份分配。`A_B_original_rule_features.csv`忠实保留共同规则特征。

## 两法与敏感性差异

{md(diff)}

Vallejo与主门比较只在173共同可分细胞上计算，不能用它代表1326或六患者。患者内各模型图、全门叠图及每方案图均保留，包括BIC不推荐的敏感性结果；无效门为NA而非外推。主门的六患者分组完整并不意味着经生物学验证。

## 核验、修复与完整性

独立Python对全部标签、4911个可计算Wilcoxon、4368个患者t/CI及BH复核：W最大误差0，细胞P最大误差约6.7e-16，患者统计最大误差约2e-13。t尾概率用独立Gauss-Legendre积分计算，没有调用R t.test输出作答案。178项检查通过；46项输入前后SHA256完全一致。合成预检还与Seurat CLR核对一致，官方接口可调用。

非科学修复均在独立任务输出：Windows中文路径/R C locale问题改为UTF-8及ASCII私有库；汇总最后重叠导出有一个括号语法错误，前面的统计已保存，修正后仅补写重叠表和回执；图例超界与默认箱线图ylim裁切稀疏非零点已修复，仅重绘图。没有因此重拟合或改样本/方法/阈值。原始日志保留。图集7份PDF共75页，另有主门PNG与渲染QA。

核验范围限于当前冻结输入到本任务门控/统计链条；不独立重做原测序比对、上游抗体实验或双细胞判定。没有权限/读取阻碍尚待解决；剩余限制是方法学和样本信息，不是运行阻塞。

## 交付入口

- [完整索引](DELIVERY_INDEX.md)
- [逐细胞值与18程序](tables/cell_values_scores.csv.gz)、[9方案标签](tables/cell_labels_all_schemes.csv.gz)、[辅助门后转换](tables/cell_ADT_threshold_transforms.csv.gz)
- [门与资格/收敛](tables/thresholds_qualified.csv)、[患者门](tables/patient_gates.csv)、[完整零计数](tables/patient_counts_zero_complete.csv)
- [全部细胞Wilcoxon](tables/cell_Wilcoxon_all_comparisons.csv)、[全部患者配对t](tables/patient_paired_t_all_comparisons.csv)、[患者均值及n](tables/patient_feature_summaries.csv)
- [Cai式配对图](figures/04_Cai_style_four_ADT_and_paired_RNA.pdf)、[全部门叠图](figures/01_all_thresholds_on_PD1_CD127.pdf)、[六患者趋势](figures/05_patient_paired_feature_trends.pdf)
- [独立核验](verification.json)、[逐项核验](checks/independent_verification.csv)、[输入冻结清单](input_manifest_pre.json)
'''
(run/'HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md').write_text(report,encoding='utf-8')
index=['# HUMAN-CD8-ADT-CAI-02 交付索引','','[先读结论与方法](HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md)','','状态：完成，独立核验通过；探索性方法限制见报告。','','## 核心表格','']
for p in sorted(td.glob('*')):index.append(f'- [{p.name}](tables/{p.name})')
index+=['','## 图集（75页）','']
for p in sorted((run/'figures').glob('*.pdf')):
 doc=fitz.open(p);index.append(f'- [{p.name}](figures/{p.name}) — {len(doc)}页')
index+=['','## 重现与来源','','- config.json：计算前固定方法、参数、定义、统计家族。','- preflight.json：真实表达读取前的合成测试、R及包版本。','- scripts/：此次运行、补正、独立核验和报告生成代码；启动器禁止已有run重复启动。','- sources/：固定官方ThresholdR源码及实际基因集来源副本。','- patients/：六患者配对核验、拟合人口CLR、BIC、所有EM对象、参数及原始日志。','- logs/server_probe/：服务器只读检查与本次本地执行依据。','- input_manifest_pre.json / checks/independent_verification.csv：冻结输入与独立核验。','- DELIVERY_MANIFEST.json：交付文件大小及SHA256（不自引用）。','']
(run/'DELIVERY_INDEX.md').write_text('\n'.join(index),encoding='utf-8')
(run/'repair_log.json').write_text(json.dumps(dict(summary_export='Syntax error after completed stats; overlap/receipt only resumed',visual='Legend clipped and boxplot ylim excluded sparse observations; full range and legend panel corrected; no numerical changes',scientific_rerun=False),indent=2),encoding='utf-8')
print('REPORT_AND_INDEX_WRITTEN')
