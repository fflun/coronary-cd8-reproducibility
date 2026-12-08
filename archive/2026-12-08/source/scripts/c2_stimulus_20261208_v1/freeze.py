from method import *
import shutil
assert not (RUN/'plan.json').exists(),'Resume the existing run; do not overwrite frozen plan'
assert all(json.loads((RUN/n).read_text())['status']=='PASS' for n in ['r_preflight.json','python_preflight.json'])
for n in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:shutil.copy2(ROOT/n,RUN/'source_snapshot'/n)
source_plan=ROOT/'reports/C2供体去重与生信扩展检索_20261208_v1/01_核查结论与生信路线.md'
shutil.copy2(source_plan,RUN/'source_snapshot/authorized_followup.md')
excl=json.loads((ROOT/'results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/programs_frozen.json').read_text())['excluded_definition_genes']
ref=pd.read_csv(RUN/'sources/human_cytokine_dict_mini.csv')
cytokines=['IL-7','IL-2','IL-15','IFN-gamma','IFN-beta']
celltypes=['CD8_T_cell','CD8_Memory_T_cell','CD8_Naive_T_cell']
ref=ref.loc[ref.celltype.isin(celltypes)&ref.cytokine.isin(cytokines)&~ref.well_biased].copy()
ref.to_csv(RUN/'inputs/reference_CD8_five_cytokines.csv',index=False)
sets={};members=[];getter=author_genesets()
for cell in celltypes:
 for direction in ['upregulated','downregulated']:
  raw,overlap=getter(types.SimpleNamespace(var_names=np.array(sorted(ref.gene.unique()))),ref,cell,direction,.01,1. if direction=='upregulated' else -1.)
  for cy in cytokines:
   genes=sorted(set(raw.get(cy,[])));clean=sorted(set(genes)-set(excl))
   for version,gs in [('clean',clean),('full',genes)]:
    key='|'.join([cell,cy,direction,version]);sets[key]=gs
   for g in genes:members.append({'reference_celltype':cell,'cytokine':cy,'direction':direction,'gene':g,'excluded_definition':g in excl})
pd.DataFrame(members).to_csv(TAB/'T01_reference_members_and_definition_overlap.csv',index=False,encoding='utf-8-sig')
dump(RUN/'inputs/gene_sets_frozen.json',sets)
plan={'date':'2026-12-08','authorization':'User: continue the proposed fixed-C2 stimulus-reference analysis; align published research and public code; no new disease cohort computation',
 'fixed_population':'2153 C2/26 work samples; primary eligibility inherited:25 samples,2148 C2,5 Donor/20 HF',
 'primary_question':'Does HF-associated C2 expression resemble independently measured human CD8 IL7-induced transcription; how does it compare with IL2/IL15 and interferon responses?',
 'primary_reference':'Human Cytokine Dictionary CD8_T_cell IL-7 upregulated clean signature; IL2/IL15/IFNgamma/IFNbeta fixed competing signatures',
 'reference_source':'HumanCytokineDict cc733cd mini dictionary; well_biased excluded; q<=.01 and logFC>=1 unchanged huCIRA defaults; no threshold sweep',
 'reference_limits':'Blood immune-cell 24h stimulation reference, not coronary C2-specific or direct patient functional assay; original resource cited as preprint, used by published EHJ2026 research',
 'signature_exclusions':excl,'secondary_signatures':'same defaults for downregulated (logFC<=-1), naive/memory reference, and original full signatures; all retained not used to replace primary',
 'gene_sets_sha256':sha(RUN/'inputs/gene_sets_frozen.json'),
 'pseudobulk':'Sum integer RNA counts per inherited patient within frozen C2. edgeR4.8.2 filterByExpr defaults using HF grouping, TMM, estimateDisp, glmQLFit/glmQLFTest default nonrobust; signed sqrt(F) ranked by logFC direction',
 'primary_contrast':'HF minus Donor, ~HF. Five fixed cytokine signatures: primary IL7 hypothesis, BH5 contextual screening; retain GSEApy native FDR separately',
 'protein_relation':'No dichotomization. Same-gene-universe ssGSEA up-signatures using GSEApy default weight .25/rank. Patient Spearman vs C2_CD127_mean (BH5), companion D_mean=C2-GZMK (own BH5); patient bootstrap10000 stratified5/20; LOO direction/effect/significance separately',
 'supporting_gene_models':'RNA counts~standardized continuous C2_CD127 (unadjusted), and ~HF+standardized C2_CD127; same filtered universe; no effect/p-value based method selection',
 'ssGSEA_group':'Welch patient-level HF-Donor effect and95%CI, BH5. Protein-adjusted? no, explanatory OLS z(score)~z(CD127)+HF with HC3 use_t',
 'background':'Reuse old AP1/STAT5/Apoptosis, C2b composition and technical tables; GZMK internal protein reference reused, not claiming a new matched GZMK RNA analysis',
 'GSEA':'GSEApy1.3.1 native prerank, min_size10 max_size1000 weight1 permutations1000 threads2 seed20261208; competitive gene-set P not a patient-label permutation',
 'ssGSEA':'TMM logCPM prior.count2, same expressed gene universe; rank/rank weight.25 permutations0; report patient tests rather than ssGSEA per-sample P',
 'checks':'gene coverage and signatures overlap; original/full/reference-subtype supplements; patient LOO on ssGSEA and leave-one-out edgeR IL7 directional ES; sample depth/source diagnostic, preserve non-significant results',
 'resources':{'CPU_budget':2,'RAM_GiB':8,'R_workers':1,'GSEA_threads':2,'parallelism':'Sequential dependent steps, two internal GSEA workers only; no server'},
 'scope_exclusions':'No cell relabeling/gating, no UMAP, no new GSE science, no GSE190570, no wet lab; not a literal full reproduction of any paper',
 'scientific_adaptations':'Patient pseudobulk ranking replaces huCIRA default cell-level S2N; edgeR QL test is a documented published standard adaptation to small patient groups, not claiming identical EHJ edgeR LRT; ssGSEA is supplementary native published method'}
dump(RUN/'plan.json',plan)
sources=['results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/frozen_C2_RNA14275.rds','results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz','results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T05_patient_joint_table_all26.csv','results/C2_CD127_RNA_COUPLING_20261208_v1/run01/inputs/programs_frozen.json','results/tables/C2_CD127_STATE_SPECIFICITY_20261206_v1/T05_primary_effects_and_direct_interaction.csv','results/tables/C2_CD127_RNA_COUPLING_20261208_v1/T13_patient_level_HF_program_comparison_secondary.csv']
# Last table name is resolved from the frozen table prefix, without changing content.
sources=[s if (ROOT/s).exists() else str(next((ROOT/'results/tables/C2_CD127_RNA_COUPLING_20261208_v1').glob('T13*')).relative_to(ROOT)) for s in sources]
dump(RUN/'input_manifest_before.json',[{'path':s,'sha256':sha(ROOT/s),'bytes':(ROOT/s).stat().st_size} for s in sources])
msg='''## 2026-12-08 C2刺激反应参考比较：已授权，真实合成预检通过\n\n已验证：复用现有Python/R私有依赖，完成合成患者计数汇总、edgeR QL模型、原huCIRA基因集函数及GSEApy prerank/ssGSEA链路预检。参考字典、5类刺激及定义基因排除在新结果前冻结。固定当前2153个C2及原25人主资格，不改名单或旧统计。\n\n计划：患者级HF对照与连续CD127联合比较，IL7为主问题，IL2/IL15/干扰素为竞争解释；全基因集及naive/memory参考仅作补充。公开参考来源不等于冠脉功能实测。未启动GSE217494或其他新队列。\n\n前轮只读核查已发现GSE217494与冠脉8组强临床记录对应、4组高度疑似冲突对应，独立供体身份未认证，因此不作为独立患者重复。\n\n[冻结方案](results/C2_STIMULUS_REFERENCE_20261208_v1/run01/plan.json) · [供体核查](reports/C2供体去重与生信扩展检索_20261208_v1/01_核查结论与生信路线.md)\n\n'''
(ROOT/'PROJECT_CURRENT.md').write_text(msg+(ROOT/'PROJECT_CURRENT.md').read_text(encoding='utf8'),encoding='utf8')
with (ROOT/'STATUS.md').open('a',encoding='utf8') as f:f.write('\n\n'+msg)
print('PLAN + REFERENCES FROZEN; no new result was inspected')
