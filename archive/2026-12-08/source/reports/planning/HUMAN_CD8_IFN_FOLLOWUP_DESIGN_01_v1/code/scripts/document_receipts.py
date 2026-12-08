"""Documentation receipts only. Does not run any scientific analysis."""
from pathlib import Path
import csv,json,hashlib,difflib
from datetime import datetime,timezone
P=Path(__file__).resolve().parents[2]
ROOT=P.parents[2]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def txt(p):return p.read_text(encoding='utf-8-sig')
def write_csv(name,rows):
    with (P/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

s=txt(P/'code/reference/gsea_funcs.R')
original=s[s.index('runGSEA <- function'):s.index('# Extract the top gene sets')].rstrip()
adapt=txt(P/'code/scripts/cai_runGSEA_adapted.R');adapt=adapt[adapt.index('runGSEA <- function'):].rstrip()
diff=list(difflib.unified_diff(original.splitlines(),adapt.splitlines(),fromfile='Cai_runGSEA_original',tofile='Cai_runGSEA_adapted',lineterm=''))
(P/'code/CAI_FUNCTION_DIFF.patch').write_text('\n'.join(diff)+'\n',encoding='utf-8')
assert sum(x.startswith('-') and not x.startswith('---') for x in diff)==1
assert sum(x.startswith('+') and not x.startswith('+++') for x in diff)==1
edge=ROOT/'results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/original_edgeR.R'
s=txt(edge);expected=s[s.index('fit_base<-function'):s.index('target_ql_test<-function')]
actual=txt(P/'code/scripts/paired_core.R');actual=actual[actual.index('fit_base<-function'):]
assert expected==actual
for n in ['synthetic_test01','synthetic_test02']:
    assert json.loads(txt(P/n/'PREFLIGHT.json'))['status']=='PASS'
assert (P/'synthetic_test01/synthetic_results.csv').read_bytes()==(P/'synthetic_test02/synthetic_results.csv').read_bytes()
receipt=dict(status='PASS',time_utc=datetime.now(timezone.utc).isoformat(),author_function_changed_lines=1,
  paired_core_bodies_identical=True,paired_source_sha256=sha(edge),synthetic_old_wrapper_vs_author_adapter_identical=True,
  real_models_run=0,real_GSEA_run=0,python_patient_join_test='PASS',R_test='synthetic_test02/PREFLIGHT.json',
  resources=dict(workers=1,threads=1),network_requests=0,package_installations=0,
  notes=['R startup inherited C.UTF-8 warnings; explicitly set valid UTF-8 locale',
         'fgsea nperm advisory retained; no switch to multilevel',
         'Documentation check first failed on Windows default GBK read; explicit UTF-8 fixed; no scientific step rerun for that repair'])
(P/'CODE_TEST_RECEIPT.json').write_text(json.dumps(receipt,indent=2)+'\n',encoding='utf-8')

rows=[]
def add(item,category,source,part,license,unchanged,change,status,output):
    rows.append(dict(item=item,category=category,source=source,source_part=part,license_or_provenance=license,
      retained=unchanged,minimal_change=change,current_status=status,answers_or_output=output))
add('Cai runGSEA','必要适配','https://zenodo.org/records/7309628','Referenced_code/gsea_funcs.R:runGSEA',
 'CC-BY-4.0; parent verified; cached source read','entire function; nperm10000; named stats; leadingEdge',
 'one fgsea call line: namespace/min5/max500/std/gseaParam1/SerialParam; external seed and duplicate check',
 'copied and synthetic-tested; one-line diff saved','rank enrichment; frozen41 untouched')
add('Cai figure code','原样沿用','https://zenodo.org/records/7309628','Code_for_figures/plot_GSEA_from_DGE_file.R',
 'CC-BY-4.0','unaltered reference source','not run machine paths/MAST/p<=.05 display filter','reference only','source audit and plotting logic')
add('paired edgeR','原样沿用',str(edge.relative_to(ROOT)).replace('\\','/'),'fit_base; qlfit',
 'existing project implementation; exact bodies plus SHA','patient+candidate; TMM; robust QL legacyFALSE; df>=5; winsor .05/.10',
 'extract functions only; no body changes','synthetic-tested; no real DE','same-patient inference after explicit authorization')
add('fgsea output wrapper','必要适配','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R','gsea; runfit',
 'project wrapper around author runGSEA','full logFC rank; seed25390341; fixed fgsea settings',
 'separate six sets x two branches planned BH n12; NA rows retained','prepared; not run on real ranks','shared/nonshared sensitivity, not ligand causality')
add('IFNa/gamma sets','必要适配','results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/resources/h.all.v7.5.1.symbols.gmt','gamma200 alpha97; Cai CD8+.cytotoxic',
 'existing MSigDB resource; source attribution, not relicensed as code','frozen41 preserved; gamma membership equality verified',
 'set intersection/difference and fixed cytotoxic overlap; not Cai original analysis','coverage inventory only','fixed definitions independent of new P values')
add('read-only joins','必要适配','reports/planning/PUBLICATION_EVIDENCE_REVIEW_20261017_v1/read_only_assembly_script.py','CSV joins and source hashing pattern',
 'new project I/O adapter; not author code','original NES/P/q/LE and deltas','contrast/background/rank scope; unique ID mapping; no cell-level test',
 'inventory run; patient join synthetic-tested','member/individual patient support')
add('UCell','本轮不做','https://github.com/carmonalab/UCell_demo','UCell_figures4paper.Rmd; UCell_mSigDB.Rmd; UCell_vignette_Seurat.Rmd; UCell_vignette_TILstates.Rmd',
 'GPL-3; parent verified','author optional template','would need package version/maxRank lock; no smoothing for inference',
 'not installed/executed','optional patient description; currently redundant')
add('decoupleR','本轮不做','https://github.com/saezlab/decoupleR_manuscript','R/process/run_rna_bench.R; renv.lock; tf_bk.html',
 'manuscript MIT; package GPL-3; parent verified','author tool template','requires network/version/target coverage; QLF signed sqrt not original t',
 'HOLD; no network/package installation','conditional TF reference, not receptor activity')
add('PRDM1','本轮不做','https://github.com/jha14/PRDM1_Tcell_atherosclerosis','codes/06_scRNAseq.R',
 'MIT; parent verified','precomputed Cluster1 score reading','script does not call AddModuleScore; cannot fill scoring gap',
 'reference only','no claim of complete raw scoring pipeline')
add('Ifngr perturbation','本轮不做','https://doi.org/10.1038/s41467-023-35948-9','Fig6e-h; Fig5',
 'parent verified paper; analysis code not obtained','causal experimental context vs observational human context',
 'full data/contrast/mapping/resource terms required','HOLD','cross-context hypothesis only')
add('muscat published IFN split example','借鉴思路；不复制源码','https://github.com/HelenaLC/muscat-comparison','LPS/analysis/5-geneset.Rmd; eaa3597930e5c4cf964852f6ee7ac5445541998e',
 'repository LICENSE absent/API null per parent; muscat and limma packages GPL-3',
 'published IFNa/IFNg XOR member display; sample-level pseudobulk logic',
 'retain project paired design and fgsea; no new camera tests; do not copy unlicensed notebook',
 'parent audited; design precedent only','fills published precedent for overlap decomposition, not a drop-in model')
add('Fernandez notebook','本轮不做','https://github.com/giannarelli-lab/Single-Cell-Immune-Profiling-of-Atherosclerotic-Plaques','2.2_scRNA-seq_Cohort_CD8_T_Cells.ipynb',
 'BSD-3-Clause per parent','author preprocessed-matrix visualization context',
 'no DGE/IFN scoring implementation to reuse','parent audited; not copied','cannot fill patient-level inference gap')
add('muscat package functions','核查参考；本轮不替换','https://github.com/HelenaLC/muscat','R/aggregateData.R; R/pbDS.R; R/utils-pbDS.R; commit861683175a1804430ced420397e72fff16fe92ed',
 'GPL-3 per parent','sample-level pseudobulk and explicit design/contrast interface',
 'sample_id needs donor x condition; default group_id/min_cells10/filterboth differ; do not source internal helper files alone',
 'not installed/copied/executed; retain existing edgeR','workflow check and future fallback only')
write_csv('METHOD_REUSE_AND_CHANGES.csv',rows)

audit=[]
def auditrow(component,path,version,license,fn,inputs,outputs,deps,purpose,fit,change,status):
    f=ROOT/path if not path.startswith('http') else None
    audit.append(dict(component=component,actual_path_or_url=path,version_or_commit=version,
      local_sha256=sha(f) if f and f.is_file() else '',license=license,function_or_section=fn,input_fields=inputs,
      outputs=outputs,dependencies=deps,original_purpose=purpose,fit_to_this_task=fit,changes=change,status=status))
auditrow('Cai runGSEA','results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1/sources/gsea_funcs.R','Zenodo7309628 v1 2022-11-10','CC-BY-4.0',
 'runGSEA(stats,gene_sets,gene_metadata,convert_to_entrez)','named numeric stats; named list of symbol vectors; NULL; FALSE',
 'pathway/ES/NES/pval/padj/size/leadingEdge','original file loads msigdbr,fgsea; this extracted FALSE-conversion path only methods+fgsea',
 'phenotype DGE ranked enrichment','same enrichment purpose; DE upstream differs','one fgsea call line; see CAI_FUNCTION_DIFF.patch','ACTUAL_CACHED_CODE_READ_AND_ADAPTED')
auditrow('Cai figure','results/HUMAN_CAI2022_S7A_METHOD_REVIEW_01_v1/sources/plot_GSEA_from_DGE_file.R','Zenodo7309628 v1 2022-11-10','CC-BY-4.0',
 'avg_logFC vector; pathway display selection','author DGE CSV; author absolute dirs; gene signatures','author GSEA plots','scater,Matrix,data.table,dplyr,egg,ggplot2,openxlsx,fgsea,tidyverse,msigdbr',
 'original phenotype figures','reference only; input and display filters unsuitable','do not run/install its full environment','REFERENCE_COPY_ONLY')
auditrow('Project paired core','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/original_edgeR.R','edgeR4.8.2/limma3.66.0/statmod1.5.2; SHA fixed','project provenance; packages own licenses',
 'fit_base(pb,ds,mask);qlfit(z)','raw genes x libraries; ds patient_unit/arm/library; frozen filter mask','design,DGEList,robust QL fit','edgeR,limma,statmod',
 'patient paired pseudobulk','same statistical unit and method','functions unchanged; real models not invoked','SYNTHETIC_PASS')
auditrow('Project fgsea wrapper','results/HUMAN_CD8_PROTEIN_BACKGROUND_01_v1/code/protein_background01_analysis.R','fgsea1.36.2/BiocParallel1.44.0; SHA fixed','project provenance',
 'gsea(res,sets,label)','feature_id/logFC all tested nondefinition; named41','all41,full_rank,all41_members','fgsea,BiocParallel,jsonlite',
 'protein-gated AB minus nonAB','same primary input contract','Cai thin-call reuse plus separate six-set sensitivity family','ADAPTER_SYNTHETIC_PASS')
auditrow('Patient delta adapter','reports/planning/HUMAN_CD8_IFN_FOLLOWUP_DESIGN_01_v1/code/scripts/patient_member_join.py','this design v1; SHA fixed','new project I/O code',
 'join;with_ids','rank source_feature_id/feature_id/symbol; wide patient delta; unique symbol-to-feature mapping','long member x patient rows with contrast and missing flags','Python3.12 stdlib',
 'new interface adaptation','needed to connect saved outputs with heterogeneous headers','no statistics or biological method added','SYNTHETIC_PASS_NOT_RUN_REAL')
auditrow('UCell author demos','https://github.com/carmonalab/UCell_demo','commit/package version NOT YET LOCKED','GPL-3 per parent','ScoreSignatures_UCell',
 'gene x cell matrix; named features','per-cell rank scores','UCell; optional Seurat','single-cell program description','optional, not a replacement for patient DE','would freeze version,maxRank, aggregation','NOT_USED')
auditrow('decoupleR author template','https://saezlab.github.io/decoupleR/articles/tf_bk.html','commit/network version NOT YET LOCKED','package GPL-3; manuscript MIT',
 'get_collectri(organism="human",split_complexes=FALSE);run_ulm(minsize=5)','gene statistic matrix; source/target/mor network','regulator activity estimates','decoupleR; fixed CollecTRI resource',
 'benchmark/TF footprint inference','conditional; not direct receptor measurement','coverage ledger and input-statistic adaptation required','HOLD_NOT_USED')
auditrow('PRDM1 author script','https://github.com/jha14/PRDM1_Tcell_atherosclerosis','commit NOT YET LOCKED','MIT per parent',
 'codes/06_scRNAseq.R: precomputed Cluster1 scores; no AddModuleScore call','processed object + precomputed score','plots/analysis from precomputed scores','full dependencies NOT audited in this branch',
 'study-specific scRNA analysis','does not replace missing raw scoring pipeline','no code imported','NOT_USED_PARENT_CODE_CHECK')
auditrow('muscat published example','https://github.com/HelenaLC/muscat-comparison','eaa3597930e5c4cf964852f6ee7ac5445541998e','repo LICENSE absent/API null per parent; no source copied',
 'LPS/analysis/5-geneset.Rmd: aggregateData -> pbDS(edgeR) -> voom/lmFit/eBayes -> camera/barcodeplot; IFNa/gamma XOR heatmap',
 'mouse LPS SCE; sample/cluster/condition labels; gene sets','sample-cluster pseudobulk, DGE, camera enrichment and plots',
 'muscat,limma,edgeR; package-specific licenses; full archived environment not installed',
 'nonpaired mouse LPS differential state','published overlap decomposition precedent; not drop-in paired human model',
 'do not inherit implicit camera contrast, hardcoded LPS coefficient/df14, label/index problems; no second test family',
 'PARENT_AUDITED_DESIGN_REFERENCE_ONLY')
auditrow('Fernandez author notebook','https://github.com/giannarelli-lab/Single-Cell-Immune-Profiling-of-Atherosclerotic-Plaques','8940932a720d38de017738c64ac6d5c9248cfe84','BSD-3-Clause per parent',
 'notebooks/2.2_scRNA-seq_Cohort_CD8_T_Cells.ipynb: load_file/export_df/set_cat_colors/load_df/widget',
 'preprocessed txt expression matrices','Clustergrammer2 visualization','Clustergrammer2; not installed',
 'visualization of processed plaque CD8 data','no DE or IFN scoring code to fill gap','none; not copied or run','PARENT_AUDITED_NOT_USED')
auditrow('muscat package','https://github.com/HelenaLC/muscat','861683175a1804430ced420397e72fff16fe92ed','GPL-3 per parent',
 'R/aggregateData.R; R/pbDS.R; R/utils-pbDS.R; aggregateData/pbDS/.edgeR',
 'raw counts SCE; cluster_id; sample_id=donor x condition; explicit paired design/contrast',
 'sample-condition aggregated counts; pseudobulk DE tables','muscat plus helpers; do not source internal files alone',
 'multi-sample differential state; defaults ~group_id,min_cells10,filterboth','sample-level logic relevant; defaults differ',
 'retain existing paired edgeR; no default replacement/environment upgrade','PARENT_AUDITED_FALLBACK_REFERENCE_ONLY')
auditrow('Mazet IFNg receptor mechanism','https://doi.org/10.1038/s41467-023-35948-9','2023 article; analysis code NOT VERIFIED','analysis code license NOT VERIFIED',
 'mechanism figures; main site access restricted in parent search','not applicable','mechanism reference','not applicable',
 'CD8 Ifngr deletion in tumor model','context only','no implementation claim; cannot infer absence of code','NOT_USED_AS_CODE')
auditrow('Uhl IFNg receptor mechanism','https://doi.org/10.1038/s41467-023-42455-4','2023 article; GSE244203 data; analysis code NOT VERIFIED','analysis code license NOT VERIFIED',
 'full text data availability; parent did not locate GitHub/Code availability','public mouse scRNA/TCR not downloaded','mechanism reference','not applicable',
 'TCR-affinity-dependent IFNg receptor effects','context only','no TCR integration or perturbation inference','NOT_USED_AS_CODE')
write_csv('CODE_SOURCE_AUDIT.csv',audit)
print(json.dumps(receipt))
