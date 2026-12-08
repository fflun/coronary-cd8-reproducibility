"""Prepare review documents/figures from existing IFN descriptions. No models."""
from pathlib import Path
import hashlib,json,shutil,sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import ifn_composition_prep01 as core
W=core.OUT;R=core.ROOT
def text(name,s):(W/name).write_text(s,encoding='utf-8')
def md(d):
    out=['| '+' | '.join(map(str,d.columns))+' |','| '+' | '.join(['---']*len(d.columns))+' |']
    out += ['| '+' | '.join(str(x).replace('|','/') for x in row)+' |' for row in d.itertuples(index=False,name=None)]
    return '\n'.join(out)
def append_sources():
    old=pd.read_csv(W/'tables/SOURCE_MANIFEST.csv').to_dict('records')
    by={x['path']:x for x in old}
    for x in core.SOURCES.values():by.setdefault(x['path'],x)
    for x in by.values():
        x['sha256_after']=core.sha(R/x['path']);x['unchanged']=x['sha256_before']==x['sha256_after'];assert x['unchanged']
    core.csv('SOURCE_MANIFEST.csv',pd.DataFrame(by.values()))

def main():
    summ=pd.read_csv(W/'tables/EXISTING_IFNG_EVIDENCE.csv');mem=pd.read_csv(W/'tables/IFN224_members_all_comparisons.csv')
    cov=pd.read_csv(W/'tables/SIX_SET_COVERAGE_ONLY.csv');wide=pd.read_csv(W/'tables/IFNG200_four_cohort_comparison.csv')
    receipt=json.loads((W/'receipts/DESCRIPTIVE_SUMMARY.json').read_text(encoding='utf-8'))
    # Inspect recorded designs, not objects or fresh biological models.
    jobs=[('GSE253903','S1','results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/workers/S1',8,6,'cell depth overlap restriction; fixed primary filter; no depth covariate','full discovery nondefinition853; current main background'),
      ('GSE246315','P8_depth','results/HUMAN_GSE246315_PATIENT_PAIRED_REPLICATION_01_v1/run01/remote_final/analysis/P8_depth',9,7,'AB within reference UMI/nFeature marginal ranges; no depth covariate','historical restricted853 gene/program output, not latest full-background sensitivity'),
      ('GSE314596','P16_depth','results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/remote/de/P16_depth',17,15,'AB within reference UMI/nFeature marginal ranges; no depth covariate','historical restricted853 gene/program output, not latest full-background sensitivity')]
    rows=[]
    for co,branch,base,rank,df,method,scope in jobs:
        cfg=core.js(base+'/parameters_before_fit.json')
        assert cfg['rank']==rank and cfg['residual_df']==df
        design=core.read(base+'/design_matrix.csv')
        nums=design.select_dtypes(include='number');rr=np.linalg.matrix_rank(nums.to_numpy())
        assert rr==rank and len(nums)-rr==df,(base,design.columns.tolist(),rr)
        rows.append(dict(cohort=co,branch=branch,status='ALREADY_EXECUTED',model=cfg['model'],design_rank=rank,residual_df=df,
            adaptation=method,scope=scope,source=base+'/parameters_before_fit.json'))
    for branch,rank,df in [('TR_Tcm',9,7),('TR_Tcm_depth',10,6)]:
        src=f'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/{branch}_design.csv';d=core.read(src)
        num=d.select_dtypes(include='number');assert np.linalg.matrix_rank(num)==rank and len(num)-rank==df
        rows.append(dict(cohort='GSE314596',branch=branch,status='ALREADY_EXECUTED_SAME_COHORT',model='~patient+AB'+(' + depth_log2_medianUMI' if branch.endswith('depth') else ''),design_rank=rank,residual_df=df,
            adaptation='within-patient centered log2 median full-gene per-cell UMI' if branch.endswith('depth') else 'protein CCR7+ CD45RA- CD45RO+ background',scope='full nondefinition780; protein gate separate from RNA definition, same cohort and RNA AB labels',source=src))
    rows.append(dict(cohort='GSE196943',branch='depth/state',status='NOT_EXECUTED_PREP_ONLY',model='UNSELECTED',design_rank=np.nan,residual_df=np.nan,adaptation='existing main rank9/df7; no approved new covariate or matching rule',scope='mixed-memory AB/CU',source='results/HUMAN_CD8_GSE196943_MIXED_MEMORY_IFN_01_v1/receipts/MODEL_START.json'))
    core.source(rows[-1]['source'])
    core.csv('EXISTING_DEPTH_DESIGNS.csv',pd.DataFrame(rows))
    for s in ['results/HUMAN_GSE253903_C1_COMMON_SUPPORT_IDENTIFIABILITY_01_v1/feasibility_receipt.json','results/HUMAN_GSE253903_C1_REFERENCE_COMPOSITION_SENSITIVITY_01_v1/run01/remote/analysis/depth_gate_receipt.json','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R']:
        core.source(s)
    # Verify actual protein feature aliases and measured coverage, not inferred receptor activity.
    panel=core.read('results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/full279_panel.csv')
    targets={'FAS.1':'CD95; state evidence only, no frozen gate here','CD45RA':'existing protein gate','CD45RO':'existing gate; alone cannot distinguish TSTEM/TPEX','CD27.1':'maturation evidence, existing targeted export','CD28.1':'maturation evidence, existing targeted export','CCR7.1':'same maturation axis as AB; existing gate','IL7R.1':'CD127; same maturation axis as AB','IFNGR1.1':'receptor abundance only, not downstream activity'}
    rawsrc='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/remote/export02/target_raw_ADT.csv.gz'
    exported=core.read(rawsrc,nrows=0).columns
    adt=panel[panel.feature.isin(targets)].copy();adt['use_limit']=adt.feature.map(targets)
    adt['in_local_targeted_export']=adt.feature.isin(exported)
    adt['new_export_needed']=~adt.in_local_targeted_export
    adt['panel_source']='results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/tables/full279_panel.csv'
    core.csv('STAGE2_ADT_FEATURE_READINESS.csv',adt)
    fields=[
      ['GSE253903','patient_unit_id; is_AB; exploratory_layer; nCount; nFeature','610 formal cells; 7 pairs','RNA-derived C1 state and frozen labels','Existing state scores share selection biology; no independent maturation axis established','READY_DEPTH_METADATA_STATE_CAUTION'],
      ['GSE246315','patient_unit; is_AB; annotation_fine; full_gene_UMI; nFeature','2214 formal cells; 8 pairs','author IL7R+ naive annotation; memory/terminal/S/effector/cytotoxic existing','S, memory4, TCF7/LEF1 and full selection features cannot be forced matched without estimand/identifiability review','READY_DEPTH_METADATA_STATE_CAUTION'],
      ['GSE314596','patient_unit; is_AB; cluster6 annotation; full_gene_UMI; full_nFeature','1302 RNA formal cells; 16 pairs','RNA atlas state plus separate protein labels for all13330','use full-gene depth, not earlier restricted-gene nCount/nFeature; protein gate labels available, FAS/IL7R/IFNGR1 need targeted export','READY_WITH_EXISTING_PROTEIN_EVIDENCE'],
      ['GSE196943','patient; layer; arm; nCount_RNA; nFeature_RNA; M_decision; state_description','5584 formal cells; 8 pairs','patient/cluster adjudicated mixed memory, RNA evidence','not pure Tcm; same RNA supports identity/state and AB; no ADT mapped in this task','READY_DEPTH_METADATA_NO_INDEPENDENT_STATE_MATCH'],
    ]
    core.csv('STAGE2_READINESS.csv',pd.DataFrame(fields,columns=['cohort','available_fields','formal_scope','state_evidence','limitations','status']))
    reuse=[
      ['existing_project','patient_member_join.py:join','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/patient_member_join.py','local source inspected','ID-based patient delta join','adapt ID/symbol schema; exclude definition25 metadata; updated full-background paths; missing remains NA','executed descriptive adapter; no new score/test'],
      ['GSEA official','GSEA.Analyze.Sets.R; leading-edge guide','https://github.com/GSEA-MSigDB/GSEA_R/blob/b49beee596ec188deaf62cb3d40d1c7c006af347/R/GSEA.Analyze.Sets.R','parent verified public source; source not vendored','binary union/intersection and Jaccard idea','read saved fgsea leadingEdge; cross-cohort application is project extension; preserve negative-NES LE','project-authored Python set operations; no copied author pipeline'],
      ['Cai 2022','runGSEA','https://zenodo.org/records/7309628','existing local attribution CC-BY-4.0; DOI10.1038/s41467-022-35281-7','named logFC ranking + fgsea','existing frozen nperm10000/seed25390341/min5/max500/std/gseaParam1/SerialParam; no new method','copied existing project adapter and attribution only; not executed this task'],
      ['existing_project','ifn_sensitivity.R:run_sets/family_BH','results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/ifn_sensitivity.R','local executed protein12 source inspected','coverage NA rows; six fixed sets; explicit BH handling','future four-cohort entry requires paths and explicit selected family; old hardcoded two protein branches cannot be reused unchanged','review-only adapter; selected_family=null; no new GSEA'],
      ['existing_project','paired_core.R:fit_base/qlfit','results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/paired_core.R','local established implementation','patient-paired edgeR','none for this stage; future covariate must be explicitly reviewed with rank/df and fixed scientific rules','no DE called; no need to replace wrapper'],
      ['muscat','pbDS design support','https://github.com/HelenaLC/muscat/blob/main/R/pbDS.R','parent verified; paper https://pmc.ncbi.nlm.nih.gov/articles/PMC7705760/','sample-level pseudobulk and custom design rationale','retain existing edgeR; total library UMI handled through offset/TMM, not duplicate covariate','method rationale only; no repository code copied'],
      ['Mazet 2023','fgsea/signature problem framing','https://doi.org/10.1038/s41467-023-35948-9','parent verified; author-specific repository not found','compare IFN response/state association','no documented complete IFNa/gamma partition workflow to claim','biological framing only'],
      ['Uhl 2023','fgsea/signature problem framing','https://doi.org/10.1038/s41467-023-42455-4','parent verified; author-specific repository not found','IFN response/signature association','not direct evidence of this project mechanism or ready full split pipeline','biological framing only'],
      ['Setoguchi 2024','bulk DESeq2/GAGE','https://github.com/eiryo-kawakami/Setoguchi_Tcell_2024/tree/664a72ae4ffbb558006e5a31f983f2e72d8200f3','parent verified; DOI10.1038/s41467-024-48704-4','compare state/inflammatory programs','different bulk methods; do not replace existing edgeR/fgsea','no code copied/executed; license not adjudicated locally'],
      ['Setoguchi 2024','scRNAseq_MHCII_vs_WT.R L223-247; L517-559','https://github.com/RukaSetoguchi/MHC_class_II/blob/fec78758e39c5d3b6e9ad94ecd180237640edfd9/scRNAseq_MHCII_vs_WT.R','parent verified; missing GO_IFNg.txt; syntax/input incompleteness','IFNg AddModuleScore ctrl5; TE cell-cycle related/unrelated split as adjacent precedent','not an IFNa/gamma split implementation; not plug-and-play','do not run whole script; no imported score'],
      ['Galletti 2020','state/protein evidence; repository mostly ATAC','https://github.com/luglilab/SP018_CD8_Galletti_et_al','parent verified; https://pmc.ncbi.nlm.nih.gov/articles/PMC7610790/','CD95/CD45RA-RO/CD27-CD28 contextual state evidence','map actual ADT aliases; CD45RO alone does not resolve TSTEM/TPEX; no ready scRNA maturation adjustment script','state preparation only; no new gate'],
      ['Traeuble 2025','protein validation structure','https://doi.org/10.1038/s41467-025-63202-x','parent verified','protein validation outside RNA prediction features','apply evidence structure only; no new mapping or redundant196943 overlap audit','no code copied; no independent validation claim for same314596 cohort'],
    ]
    core.csv('METHOD_REUSE_AND_CHANGES.csv',pd.DataFrame(reuse,columns=['source','function_or_section','location','provenance','borrowed_part','minimal_change_or_limit','actual_use']))
    ref=W/'code/reference';ref.mkdir(exist_ok=True)
    for name in ['ifn_sensitivity.R','cai_runGSEA_adapted.R','patient_member_join.py']:
        src=core.source('results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/code/scripts/'+name);shutil.copyfile(src,ref/name)
    src=core.source('reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1/code/reference/ATTRIBUTION.md');shutil.copyfile(src,ref/'ATTRIBUTION.md')
    core.source('results/HUMAN_CD8_FULLBACKGROUND_VALIDATION_01_v1/code/paired_core.R')
    # Membership summaries are descriptive and retain the original six definitions.
    part=mem[(mem.role=='PRIMARY') & mem.in_gamma].groupby(['analysis_id','set_partition']).agg(defined_n=('gene','size'),covered_n=('testable','sum'),negative_n=('direction',lambda x:(x=='negative').sum()),LE_n=('leading_edge',lambda x:(x==True).sum())).reset_index()
    core.csv('GAMMA_PARTITION_DESCRIPTION.csv',part)
    rem=mem[mem.gene.isin(receipt['gamma196_removed'])];core.csv('GAMMA196_REMOVED_MEMBERS_AUDIT.csv',rem)
    # Figure genes chosen by existing LE membership, not new significance.
    primary=summ[summ.role=='PRIMARY'].analysis_id.tolist();selected=wide[wide.LE_cohorts_n>=2].sort_values(['LE_cohorts_n','gene'],ascending=[False,True])
    matrix=np.array([[row[f'logFC__{c}'] for c in primary] for _,row in selected.iterrows()],float)
    bound=max(abs(matrix[np.isfinite(matrix)]));fig,ax=plt.subplots(figsize=(8,10))
    cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#d7d7d7')
    im=ax.imshow(np.ma.masked_invalid(matrix),cmap=cmap,vmin=-bound,vmax=bound,aspect='auto')
    ax.set_xticks(range(4),['253903\n7 pairs','246315\n8 pairs','314596\n16 pairs','196943\n8 pairs'])
    ax.set_yticks(range(len(selected)),selected.gene);ax.tick_params(labelsize=9)
    for i,(_,r) in enumerate(selected.iterrows()):
        for j,c in enumerate(primary):
            if pd.isna(r[f'logFC__{c}']):ax.text(j,i,'NA',ha='center',va='center',fontsize=7)
            elif r[f'leading_edge__{c}']==True:ax.text(j,i,'*',ha='center',va='center',fontsize=12)
    ax.set_title('Existing IFN-gamma contribution genes\nAB minus C+U; * saved leading edge',fontsize=13)
    fig.colorbar(im,ax=ax,label='Existing paired edgeR log2 fold change',fraction=.035,pad=.035)
    fig.text(.02,.02,'Descriptive selection: leading edge in >=2 cohorts; gray = not testable.\nSources: frozen full ranks 853/3447/1159/6064; no new DE/GSEA.\nDifferent backgrounds/coverage; not independent validation of a selected module.\nPython '+sys.version.split()[0]+' / matplotlib '+matplotlib.__version__,fontsize=8)
    fig.tight_layout(rect=[0,.09,1,1]);fig.savefig(W/'figures/IFNG_LE_comparison.png',dpi=180);fig.savefig(W/'figures/IFNG_LE_comparison.pdf');plt.close(fig)
    main=summ[summ.role=='PRIMARY'][['cohort','patients','full_rank_n','gamma_covered','leading_edge_n','NES','q_existing_original_family']].copy()
    for k in ['NES','q_existing_original_family']:main[k]=main[k].map(lambda x:f'{x:.6f}')
    text('reports/ONE_PAGE.md',f'''# IFN贡献成员对照与第二阶段准备（2026-10-19）

**已完成：复用四队列全背景既有结果作描述性对照；第二项仅准备。** 本轮DE/GSEA/评分/重标注/SSH均为0。没有新设显著性检验家族，旧q保持原值。

{md(main)}

上表是各队列既有AB−CU患者配对结果；背景依次为C1混合记忆、作者IL7R+naive、cluster6 naive/Tcm-like、审定mixed-memory。不能称为严格同一细胞状态的重复。**246315 q=0.116206不显著**。253903的853是发现队列完整非定义背景；246315/314596已更新至3447/1159，未沿用旧827/763。

200成员中28个在四队列皆可检验，11个皆为负；四队列共同LE为 **{', '.join(receipt['LE_all4'])}**。这是数据选出的描述性交集，不是预先指定模块的独立验证，不新增交集P值。成员缺失区分固定符号表无精确匹配、固定表达过滤、定义相关排除，均不填0。无精确符号匹配不等于未测到该基因，本轮未新作同义名映射。见[逐基因表](../tables/IFNG200_four_cohort_comparison.csv)、[带可检验性LE矩阵](../tables/IFNG_leading_edge_observable_matrix.csv)、[图](../figures/IFNG_LE_comparison.png)。

**六集合目前有什么：** 四RNA队列原41集合只有IFNγ，无IFNα；六集合新检验未执行。覆盖已核：α-only为253903 3、246315 9、314596 4、196943 12；253903/314596不足原min5，246315属5–9低覆盖。shared73/γ-only127/α-only24只是集合交并，不能指认为特异刺激。γ196确实删除B2M/CCL5/GZMA/KLRK1。314596蛋白背景及其深度分支此前已执行6×2=12计划项，10可检验，无q<0.05；其旧12项q与上表原41家族q分开保留。

**第二项准备好了什么：** 精确核对9710个正式细胞、39个患者配对的既有UMI/nFeature、冻结标签与状态注释。253903 S1、246315 P8_depth、314596 P16_depth早已做过“深度范围限制”，并非加入深度协变量；后两队列的历史程序检验仍是限制853背景。314596蛋白分支才实际加入患者内中心化log2每细胞UMI中位数，rank10/df6；196943没有该分支。详见[准备清单](STAGE2_PREPARATION.md)。

**下一步待审阅：** 先决定六集合问题与校正范围（每队列6项或跨四队列24项，配置当前null/未授权），再决定是否需要额外状态/深度敏感性。保留原科学规则，不把RNA定义变量全部强行匹配；总pseudobulk UMI已用于offset/TMM，不能机械重复校正。低IFNγ响应不等于低IFNγ产生或因果抑制。

借鉴来源与可省代码部分见[方法复用比较](METHOD_COMPARISON.md)；公共文献/代码由父任务核查并提供，当前本地适配只使用现成结果与项目代码。
''')
    depths=pd.read_csv(W/'tables/STAGE2_depth_overlap_description.csv').groupby('cohort').agg(AB=('AB_n','sum'),in_both_marginal_ranges=('AB_in_both_CU_marginal_ranges_n','sum'),median_patient_UMI_ratio=('median_UMI_AB_over_CU','median')).reset_index()
    depths.median_patient_UMI_ratio=depths.median_patient_UMI_ratio.round(3)
    text('reports/STAGE2_PREPARATION.md',f'''# 第二项：状态与深度敏感性准备，未运行新增模型

已验证的正式成员和协变量已导出至 `STAGE2_existing_formal_cell_covariates.csv`；患者/组摘要见 `STAGE2_patient_arm_depth_summary.csv`。未读取大型counts或Seurat对象，未增评分、门限、匹配或聚类。

{md(depths)}

“双边际范围”仅统计AB落在同患者CU的UMI最小–最大、nFeature最小–最大区间内的现有细胞数。它既不证明联合共同支持，也不构成新纳入标准。比值是各患者AB/CU每细胞UMI中位数比值的中位数；没有细胞级P值。314596主RNA背景903个AB仅649落在双边际范围，提示直接匹配可能明显改变目标人群；不据此选择新阈值。

## 先复用已有工作

- 253903 S1：同7患者、固定864拟合基因，rank8/df6；原模型只含患者和组别。另有**不同问题AB−U**的六患者共同支持审计：QSA6联合凸包只含AB18/U11，0患者满足当时5/10条件；深度限制曾只剩5合格患者并停止模型。这些不能替代本轮7患者AB−CU结果，也不能重复启动已停止分支。
- 246315 P8_depth：8患者rank9/df7；314596 P16_depth：16患者rank17/df15。二者都是选择现有深度重叠成员后仍用患者+AB模型，固定主拟合过滤。原853限制结果确实存在；尚无本轮最新全背景的相应程序汇总。若以后只需导出，先核旧fit归档，不能擅称可零拟合导出。
- 314596 TR_Tcm_depth：实际 `log2(median_cell_UMI)` 后按患者减均值，rank10/df6。用同一蛋白背景、780非定义排序；旧模型和GSEA已有，不重复跑。它是项目适配选项，不是某论文规定的万能校正公式。保存的患者delta为未调整表达差值，不改称调整后反应。
- 196943：本轮mixed-memory主模型rank9/df7；尚未执行深度/状态敏感性。原H/I数据交叠已处理，不重复身份大审计。
- 旧冠脉cluster0对8的深度分析比较对象不同，不能记为本问题已完成。

## 可用状态证据与缺口

四队列均有既有RNA注释，但memory、terminal、S、TCF7/LEF1检出等参与或紧邻AB定义；固定完整选择规则后标签无独立变化，不适合强行“全定义变量匹配”。现成非定义成熟度评分是否足够独立、覆盖是否合适仍待评估，当前未生成新评分或阈值。

314596有真实ADT：FAS.1=CD95（冻结入口检出13135/13330）、CD45RA 8918、CD45RO 12818、CD27.1 5677、CD28.1 10264、CCR7.1 4208、IL7R.1=CD127 7230、IFNGR1.1 1968。检出不是阳性阈值，也不是功能活性。现成目标导出含CD45RA/RO、CD27/28、CCR7等；`STAGE2_ADT_FEATURE_READINESS.csv`逐项标出FAS/IL7R/IFNGR1是否需要新导出。原蛋白门、阈值状态可直接盘点；新的蛋白门未获授权。

Galletti的CD95/CD45RA-RO/CD27-CD28可提供状态证据框架，但公开仓库主要ATAC，没有可直接运行的scRNA成熟度校正脚本；CD45RO单独不能区分TSTEM/TPEX。CCR7、CD127、LEF1依然沿AB的同一生物轴，独立蛋白测量不等于独立生物学维度。Traeuble可借“未用于预测的蛋白作验证”结构，但本轮不新mapping，同队列蛋白结果不是独立外验。

## 待定模型而非已完成分析

未来如确需新敏感性：先冻结科学问题、合适协变量及其定义，再核同患者组内支持、设计满秩/df、与组别共线性和拟合基因范围；仍沿用当前配对edgeR，输出明确调整后的估计目标。不能把全部pseudobulk UMI机械加协变量：library offset/TMM已处理测序规模。任何成熟度摘要需排除直接定义泄漏并核覆盖，不能为显著性换基因/换阈值。拟合前须在现有私有环境完成对应新增接口合成预检；此时未批准、未执行。
''')
    text('reports/METHOD_COMPARISON.md','''# 方法复用与论文比较

最直接可运行的部分是本项目已有的配对edgeR、Cai适配fgsea及患者delta导出；此次没有换统计方法。新代码只处理路径、ID字段、覆盖/缺失、集合交集和表图。

|来源|借鉴什么|能否整份复用|本轮使用|
|---|---|---|---|
|[GSEA官方leading-edge文档](https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/#running-a-leading-edge-analysis)与固定commit的GSEA_R|union/intersect成员矩阵、Jaccard|读取现有fgsea leadingEdge即可；跨队列为本项目扩展|已做描述性集合对照；未复制仓库代码|
|[Cai2022](https://doi.org/10.1038/s41467-022-35281-7)，[作者Zenodo](https://zenodo.org/records/7309628)|命名logFC+fgsea|现成项目适配已验证；有CC-BY-4.0来源声明|保留原排序/参数；新六集合尚未运行|
|[Mazet2023](https://doi.org/10.1038/s41467-023-35948-9)、[Uhl2023](https://doi.org/10.1038/s41467-023-42455-4)|IFN响应与状态关联、fgsea/签名分析框架|未核到作者专属仓库，也非完整IFNα/γ交并拆分流程|问题框架，不声称用了原作者代码|
|[Setoguchi2024](https://doi.org/10.1038/s41467-024-48704-4)|IFNγ程序；TE细胞周期相关/无关拆分作为相邻先例|bulk是DESeq2+GAGE；scRNA脚本缺GO_IFNg.txt并有语法/输入缺口|不替换edgeR，不运行原脚本，不把其当IFNα/γ拆分|
|[muscat原文](https://pmc.ncbi.nlm.nih.gov/articles/PMC7705760/)，[pbDS](https://github.com/HelenaLC/muscat/blob/main/R/pbDS.R)|样本级聚合与自定义设计|现有edgeR包装已覆盖，不必改工具|统计设计依据|
|[Galletti2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7610790/)，[仓库](https://github.com/luglilab/SP018_CD8_Galletti_et_al)|状态/蛋白证据框架|主要ATAC，无现成scRNA成熟度校正流程|对应已测ADT，保留定义/生物轴限制|
|[Traeuble2025](https://doi.org/10.1038/s41467-025-63202-x)|未用于RNA预测的蛋白验证结构|仅借验证结构|不新mapping，不升级为独立外验|

公共来源由父任务本轮提供核查回执；本地仅核项目现有代码与输入。具体commit、函数、行段、许可证状态、改动及是否运行均见 `tables/METHOD_REUSE_AND_CHANGES.csv`。未确认许可的外部脚本不复制、不运行。局部副本为原项目adapter，来源声明随附；不可把本项目适配称为原作者流程原样重跑。
''')
    text('README.md','''# IFN composition and sensitivity preparation

先读 [一页结果](reports/ONE_PAGE.md)。所有新表在tables，图在figures，源文件哈希在tables/SOURCE_MANIFEST.csv。

本轮执行：复用四队列最新完整非定义排序和已保存leadingEdge，ID连接患者delta，描述集合/深度覆盖。未运行任何新DE/GSEA、评分、标签重算或匹配。GSE314596蛋白两分支单独列示。

可复现（项目根目录，Python3.12.10/pandas3.0.5/numpy2.5.2；现有环境，无安装）：

```powershell
python scripts/ifn_composition_prep01.py --synthetic
python scripts/ifn_composition_prep01.py
python scripts/ifn_composition_prep01_deliver.py
```

第一脚本只读取现成CSV/JSON；第二脚本只核小型design、准备清单与作图。输出限制本新目录。原始表/原模型不改写。每次重建后应保存运行日志并核source manifest。

`inputs/SIX_SET_REVIEW_ONLY.json` 为不执行草案：approved=false、selected_family=null、new_GSEA_authorized=false。下一阶段应先选定科学问题与检验家族，而不是为获得显著性调整家族。可讨论每队列6项或跨四队列24项；没有自动默认。旧原41家族q、蛋白12计划项q不重算。

最小R入口见 `code/ifn_sixset_adapter_REVIEW_ONLY.R`，仅定义函数，不自动运行；真实入口必须满足审核配置、哈希、版本和环境预检。`code/reference/`是既有项目代码副本与来源声明，旧硬编码路径不可直接执行本任务。复用run_sets，增加显式家族选择、四队列路径与元数据排除；不改核心fgsea。

待验证：严格同成熟状态的独立性、调整后IFN效应、受体下游功能及因果。计划：经审阅后才选择必要的最小新增敏感性；本轮没有把计划写成结果。
''')
    text('reports/EXECUTION_LOG.md','''# 执行回执

2026-10-19，本地只读源文件+新目录输出。先读取PROJECT_CURRENT和当前授权。合成接口测试通过（交集/Jaccard、缺失不是零、definition25不是患者列）。真实描述脚本完成：四队列主排序853/3447/1159/6064，200γ成员/224α∪γ成员，39配对9710细胞。无安装、网络、远端连接或新科学模型。

普通适配：现有patient_member_join把除ID以外列视作患者；本次最新delta多出definition25元数据，因此明确排除，防止把布尔定义字段当患者响应。253903既有contrast名AB_minus_reference按其实际CU参考明确标注AB_minus_CU；源文件不变。旧246315/314596限制背景路径替换为已完成的全背景结果。没有失败的科学执行或重跑模型。

新增GSEA配置保持未授权；R adapter仅语法/合成防护验证，不读取真实研究排序运行GSEA。论文补充来源已合入，未下载或执行外部未确认许可代码。完整复用/改动、source SHA与测试记录见相关CSV/receipts。
''')
    append_sources()
    shutil.copyfile(Path(__file__),W/'code'/Path(__file__).name)
    print(json.dumps({'status':'DOCUMENTS_PREPARED','source_files':len(pd.read_csv(W/'tables/SOURCE_MANIFEST.csv')),'depth_designs':len(rows),'adt_fields':len(adt)},ensure_ascii=False))

if __name__=='__main__':main()
