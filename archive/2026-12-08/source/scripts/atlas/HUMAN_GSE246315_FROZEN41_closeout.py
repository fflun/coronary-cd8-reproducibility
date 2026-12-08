"""Package verified tables/figures, preserve logs, and seal; never runs enrichment."""
import json,hashlib,csv,shutil,datetime
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];TASK='HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01'
RUN=ROOT/'results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1';REVIEW=RUN/'review'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def js(p):return json.loads(p.read_text(encoding='utf-8'))
def fmt(x):return 'NA' if pd.isna(x) else f'{x:.4g}'
def md(df):return '|'+ '|'.join(df.columns)+'|\n|'+'|'.join(['---']*len(df.columns))+'|\n'+'\n'.join('|'+ '|'.join(str(x) for x in row)+'|' for row in df.itertuples(index=False,name=None))
assert not (RUN/'seal_receipt.json').exists(),'Do not reseal unchanged completed package'
r=js(REVIEW/'review_receipt.json');cfg=js(RUN/'design_freeze.json');pr=js(RUN/'remote_final_process_check.json')
assert r['check_failures']==0 and all(not x['task_process_still_running'] for x in pr['phases'])
assert js(RUN/'remote/analysis/exit.json')['exit']==0
allr=pd.read_csv(REVIEW/'all_branches_all41.csv');cov=pd.read_csv(REVIEW/'branch_coverage.csv');p=allr[allr.branch=='P8'];core=p[p.core17]
labels={'PRIMARY_SUPPORT':'主要验证支持','SAME_DIRECTION_EXPLORATORY':'同向探索性支持','DIRECTION_ONLY':'仅方向一致','NOT_EVALUABLE':'覆盖不足NA','OPPOSITE_DIRECTION':'反向','SUPPLEMENTARY_SUPPORT':'补充统计支持'}
tab=pd.DataFrame({'集合':core.pathway,'外部覆盖':core['size'],'发现NES':core.discovery_NES.map(fmt),'外部NES':core.NES.map(fmt),'主BH':core.padj_discovery17.map(fmt),'全集BH':core.padj_all.map(fmt),'分级':core.evidence_grade.map(labels)})
alltable=p.merge(cov[['branch','n_patients','candidate','reference']],on='branch',validate='many_to_one');alltable.to_csv(REVIEW/'P8_all41_with_denominators.csv',index=False)
shutil.copy2(REVIEW/'P8_all41_with_denominators.csv',ROOT/f'results/tables/{TASK}_P8_all41_with_denominators_v1.csv')
ct=cov[['branch','n_patients','candidate','reference','estimable']].rename(columns={'branch':'分支','n_patients':'患者数','candidate':'候选','reference':'参照','estimable':'可评基因'})
task=ROOT/f'reports/tasks/{TASK}_executor_task_v1.md'
report=f'''# GSE246315固定41程序外部复现：执行报告

2026-10-16。`{TASK}`。

**EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW / STOPPED**。

## 简单结果

本次把颈动脉发现端的程序差异放到另一批患者已有的配对DE结果中核验。预先固定的17项里，15项可评价且全部同向；7项达到主要验证标准，6项获得同向探索性支持，2项仅方向一致；另2项覆盖不足保留NA。

最清楚的重复信号是候选相关的**效应/细胞毒及IFN-γ响应转录特征较低**。MYC集合虽保持正向，但未达到统计支持；不能把原来所有程序都写成复现成功。本次增加的是程序层面的外部证据，不只是再数一次19个基因中显著几项。

## 1. 实际输入与计算

主分析8患者CEA3/6/7/8/9/10/11/12，1,578候选、636参照。复用已验收的适配IL7R状态背景、同患者候选—参照配对DE；并非重新建立原C1分区。固定853来源基因中827可评价，8项MAPPING_UNAVAILABLE、18项LOW_EXPRESSION保持原原因。12个分支实际均827可评价，这是原表结果，不是本轮强制交集。

{md(ct)}

本次未读取原始表达、未重拟合DE。核对既有设计矩阵的candidate_statuscandidate列与参照为基准的代码，确认正logFC为候选较高；旧external_effect='NOT_EXECUTED'只是遗留占位字段，实际读取已验收estimable、reason及logFC。全部源表与旧manifest一致。

固定41集合沿用发现端gene_sets41.json，SHA256 `{cfg['staged'][[x['path'] for x in cfg['staged']].index('gene_sets41.json')]['sha256']}`。主17名单在本轮任何外部富集之前，按冻结发现FDR<0.05生成并保留方向，SHA256 `{cfg['core17_sha256']}`。

R4.5.3、fgsea1.36.2 fgseaSimple；signed logFC排序，ties按source_feature_id；seed25390341，10,000次，minSize5/maxSize500、scoreType std、gseaParam1。复用任务私有环境，2分支worker×1内部线程、4GiB预算，输出目录隔离。

17主family中实际15项可检验，按这15项计算padj_discovery17；全部41中实际34项可检验，另算padj_all。固定17名单不变，NA两项不在P校正分母中、不补成零。主判定只使用主BH，不逐项选择较小校正值；非核心项只按全集BH报告补充结果。

## 2. 全部17项主验证结果

{md(tab)}

7项主支持均为负向：CD8+.EM、CD8+.cytotoxic、NK-like.cytotoxicity、NKT、NK.complete、IFN-γ response及antigen processing/cross-presentation。前6项也通过全集BH；最后一项主BH0.03249而全集BH0.05155，两者并列，不更换判定口径。

这些集合共享效应相关成员，不是7条彼此独立的生物学发现，也不把NK/NKT命名转成细胞谱系重注释。主要证据可以概括为效应/细胞毒及免疫响应相关转录方向的重复。

NK-like.activating和NK均仅覆盖4个基因，保持NA。MYC外部NES+0.912、主BH0.599；Central memory外部NES−0.949、主BH0.583，均只有方向一致。

## 3. 全集与NES一致性

全部41项中34项可评价、7项NA。两端共同可评价34项中27项同向、7项反向。Pearson r=0.681、Spearman rho=0.820；核心15项为15/15同向、r=0.951、rho=0.757。系数仅描述集合层面的排序关系，集合重叠且主17在发现端已选择，不附独立显著性P，也不把r当作患者级复制率。

非核心集合中，氧化磷酸化（NES−1.723，全集BH0.01596）、呼吸电子传递（−1.751，0.01424）及KEGG JAK–STAT（+1.956，0.02518）为补充统计支持。其余完整结果及反向项均在全41表中。

Progenitor.exhausted不属于主17，本次NES−1.058、全集BH0.558，覆盖6项；与发现端的正向未显著结果方向不同。这里报告实际数值，不将这类低覆盖、未显著集合当作候选身份的判决。

## 4. 参照、深度及逐患者剔除

- 15个可评主集合在8次LOO中均保持P8方向。CD8+.EM、CD8+.cytotoxic、NK-like.cytotoxicity、NKT、NK.complete、cross-presentation在8/8次LOO达主要标准；IFN-γ在6/8次达到，去CEA8或CEA12后未显著但仍负向。
- IFN-γ的LOO NES为−1.953至−1.377；主P8为−1.699、主BH0.01909；P8_depth为−1.816、主BH0.00903。方向和统计强度分开记录，不因某次LOO未显著直接判为单人驱动。
- P8_depth保留6项主支持：cross-presentation仍负向（−1.567），主BH变为0.05863。depth只是旧候选落入同患者参照UMI和nFeature各自min–max范围的敏感性，不是新增深度协变量调整。
- U7与同七人C+U（LOO_11）均为7项主支持。Central memory由LOO_11的−0.939变为U7的+1.032，二者均未显著；U7_depth又为−0.943。这一项对参照组成/旧深度范围有敏感性。
- MYC在所有分支均正向，但所有分支均未达到主要标准。效应方向保留与显著复现不是同一判断。

12分支全表与sensitivity_summary逐项列出NES、双BH、LOO范围和方向变化，LOO_11只运行一次。

## 5. 哪些基因支持这些程序

|集合|发现/外部leading-edge数|共同成员|实际差异|
|---|---|---|---|
|CD8+.EM|10/6|APOBEC3G、CCL4、CST7、CTSW、GZMA、HCST（6）|发现端另有CD81、CD8A、ITGB2、TUBA4A|
|CD8+.cytotoxic|4/3|CCL4、CST7、GZMA（3）|发现端另有CD8A|
|IFN-γ response|11/16|BST2、CD69、CD74、GZMA、HLA-A、HLA-DRB1、ISG15、PSMB9（8）|两端其余成员不同，外部增加IRF1、LY6E、PSMB8、PSME1/2等贡献|
|MYC targets V1|26/26|14个，包括RPL/RPS及RNA处理成员|即使部分成员共同，外部整个集合未显著|
|cross-presentation|18/18|10个，包括HLA-A/C、B2M、PSMB8/9等|反映相关成员的表达排序，不由集合名字推断实际交叉呈递功能|

共同与不同成员、基因可评价性及现成logFC已逐集合/逐分支输出。不同成员不自动归因为dropout。若论文采用程序表述，应突出多个集合共同支持的转录特征，并展示重复贡献基因，而不是将每个集合名称当成新机制。

## 6. 图件、复核与执行回执

- 4张图均有PNG及矢量PDF：核心17双向NES对照、全41对照、两面板NES散点、核心17×12分支敏感性图；已目视核对文字、NA、图例与数值。初版图例靠近轴标签，已只调整排版。
- 合成环境预检8类检查通过。正式分析12分支、492集合行、exit0；无正式运行error/warning。{r['checks']}条本次逐项数值/完整性检查通过，覆盖输入、rank、独立ES复算、双BH、NA、分级、相关系数及设计方向；检查条数不是独立科学证据数。
- 首次预检发现汇总处多余括号，正式分析前局部修复并保留旧代码及退出日志；修复不改变科学参数。打包Python最初未加载绘图库，后复用已存在private_packages；相关系数复核用numpy及平均秩，无新增安装或科学模型替换。
- {len(cfg['protected_inputs'])}项本次保护来源及全部staged输入前后一致；旧发现与旧外部科学结果未改。远端原任务进程均已结束，无新增RDS。STATUS历史保留，PROJECT_CURRENT只追加本轮执行状态。
- 任务书SHA256 `{sha(task)}`；设计SHA256 `{sha(RUN/'design_freeze.json')}`。完整交付以output_manifest.csv逐文件记录，日志封存。

## 7. 可交给统筹者的Results摘要

在GSE246315八患者既有配对比较中，预先固定的17个发现端显著集合有15项可评价，全部保持相同富集方向，其中7项通过主验证family的BH校正。重复信号主要涉及较低的效应/细胞毒及IFN-γ响应相关转录特征；CD8效应/细胞毒集合在逐患者剔除、参照组成及旧深度范围敏感性中保留支持。MYC目标集合仅保持正向，未达到统计支持，Central memory对参照组成敏感。共同贡献基因与已有GZMA、CST7、CCL4和HLA-DRB1结果相衔接，使原先的基因层面重复进一步形成程序层面的证据。

本轮已完成并停止，等待统筹者验收后决定论文如何整合；不自动启动临床、身份或其他模态分析。

## 文件入口

- [完整492行结果](../results/tables/{TASK}_all_branches_all41_v1.csv)
- [核心图](../results/figures/{TASK}_core17_NES_comparison_v1.png)
- [NES散点](../results/figures/{TASK}_NES_concordance_scatter_v1.png)
- [敏感性表](../results/tables/{TASK}_sensitivity_summary_v1.csv)
- [贡献基因对照](../results/tables/{TASK}_leading_edge_comparison_v1.csv)
- [任务书](tasks/{TASK}_executor_task_v1.md)
- [输出manifest](../results/HUMAN_GSE246315_FROZEN41_PROGRAM_REPLICATION_01_v1/output_manifest.csv)
'''
(ROOT/f'reports/{TASK}_executor_evidence_v1.md').write_text(report,encoding='utf-8')
repairs=dict(environment_parse_error='unexpected closing parenthesis; initial environment exit1 retained; corrected before any external GSEA',local_packaging_errors=['ModuleNotFoundError scipy: replaced optional independent coefficient check with numpy covariance/average ranks','ModuleNotFoundError matplotlib: reused existing verified private_packages path'],scientific_parameters_changed=False,scientific_branches_rerun=0,visual_fix='legend spacing only')
(RUN/'engineering_repairs.json').write_text(json.dumps(repairs,indent=2))
(RUN/'visual_QA.json').write_text(json.dumps(dict(figures=['core17_NES_comparison','all41_NES_comparison','NES_concordance_scatter','core17_sensitivity'],PNG_visually_checked=True,PDF_same_vector_source=True,legend_overlap_fixed=True),indent=2))
shutil.copy2(RUN/'execution.jsonl',RUN/'execution.jsonl.sealed')
shutil.copy2(ROOT/'PROJECT_CURRENT.md',RUN/'administrative/PROJECT_CURRENT.md.final_snapshot')
code=[ROOT/f'scripts/atlas/HUMAN_GSE246315_FROZEN41_{n}.py' for n in ['prepare','transport','review','closeout']]+[ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN41_run.R']
files=[p for p in RUN.rglob('*') if p.is_file()]+code+[task,ROOT/f'reports/tasks/{TASK}_plan_v1.md',ROOT/f'reports/{TASK}_executor_evidence_v1.md']
files+=list((ROOT/'results/tables').glob(TASK+'_*_v1.csv'))+list((ROOT/'results/figures').glob(TASK+'_*_v1.*'))
rows=[dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(set(files))]
pd.DataFrame(rows).to_csv(RUN/'output_manifest.csv',index=False)
for x in rows:
 p=ROOT/x['path'];assert p.stat().st_size==x['bytes'] and sha(p)==x['sha256']
seal=dict(status='EXECUTION_COMPLETE_AWAITING_CONTROLLER_REVIEW',artifacts=len(rows),manifest_sha256=sha(RUN/'output_manifest.csv'),protected_sources=len(cfg['protected_inputs']),staged_inputs=len(cfg['staged']),scientific_branches=12,DE_refits=0,expression_read=False,task_processes_running=False)
(RUN/'seal_receipt.json').write_text(json.dumps(seal,indent=2));print(json.dumps(seal,indent=2))
