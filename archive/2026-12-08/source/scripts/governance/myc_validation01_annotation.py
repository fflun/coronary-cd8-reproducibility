"""Annotation-based decomposition, independent of effects/significance."""
from pathlib import Path
import json,re,hashlib
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_CD8_MYC_VALIDATION_01_v1';B=ROOT/'results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/tables'
a=pd.concat([pd.read_csv(f,sep='\t').fillna('') for f in sorted((R/'sources').glob('UniProt_MYC_*.tsv'))]).set_index('Gene Names (primary)')
sets=json.loads((R/'inputs/gene_sets41.json').read_text(encoding='utf-8'));genes=sets['HALLMARK_MYC_TARGETS_V1']
alias=json.loads((R/'sources/UniProt_PHB_alias.json').read_text(encoding='utf-8'));assert alias['genes'][0]['geneName']['value']=='PHB1' and 'PHB' in [x['value'] for x in alias['genes'][0]['synonyms']]
pattern=re.compile(r'(?<!post-)(?<!post )\btranslat(?:ion|ional)|RNA processing|RNA splicing|ribosom[^;]*(?:biogenesis|assembly)|tRNA[^;]*(?:aminoacylation|export)|mRNA[^;]*(?:processing|export|stability|catabolic)',re.I)
rows=[]
for gene in genes:
 primary='PHB1' if gene=='PHB' else gene;r=a.loc[primary];assert isinstance(r,pd.Series)
 structural=('GO:0003735' in r['Gene Ontology (molecular function)']) or bool(re.fullmatch(r'(?:MRPL|MRPS|RPL|RPS)\d+[A-Z]?|RPLP0',gene))
 terms=[x for x in r['Gene Ontology (biological process)'].split('; ') if pattern.search(x)]
 # Apply the same functional-text fallback to every member, before joining effects.
 if not terms:
  terms=['UniProt function: '+x.strip() for x in r['Function [CC]'].split('. ') if pattern.search(x)]
 category='ribosomal_structural' if structural else 'translation_RNA_processing' if terms else 'other_MYC_targets'
 note=''
 if gene=='RACK1':category='translation_RNA_processing';note='40S-associated scaffold and signaling regulator; boundary case, not canonical RPL/RPS structural protein'
 if gene=='RAN':category='other_MYC_targets';note='General nucleocytoplasmic transport of proteins and RNA; boundary with RNA export, retained as other'
 if gene=='HNRNPU':note='Multifunctional DNA/chromatin and RNA-splicing protein'
 if gene=='RSL1D1':note='Translation regulation; ribosomal-L1-like name is not evidence of canonical ribosomal structural membership'
 if gene in ['NPM1','APEX1','C1QBP','COPS5','NDUFAB1','XPO1','PPM1G']:note='Multifunctional; RNA-related GO association does not imply exclusive RNA function'
 rows.append(dict(gene=gene,annotation_primary=primary,accession=r['Entry'],category=category,classification_evidence='GO:0003735/canonical ribosomal protein annotation' if structural else '; '.join(terms) if terms else 'Other functions in attached UniProt annotation; no selected structural/translation-RNA rule matched',ambiguity_note=note,alias_note='UniProt explicitly lists PHB synonym of PHB1; frozen symbol unchanged' if gene=='PHB' else '',source_url='https://www.uniprot.org/uniprotkb/'+r['Entry']+'/entry',protein_name=r['Protein names'],GO_BP=r['Gene Ontology (biological process)'],GO_MF=r['Gene Ontology (molecular function)'],function_annotation=r['Function [CC]']))
d=pd.DataFrame(rows);assert len(d)==200 and d.gene.is_unique
effects=pd.read_csv(B/'all_tested_gene_effects.csv');le=pd.read_csv(B/'all41_leading_edge_long.csv');le=set(le.loc[le.pathway=='HALLMARK_MYC_TARGETS_V1','feature_id']);d['baseline_leading_edge']=d.gene.isin(le)
d=d.merge(effects,left_on='gene',right_on='feature_id',how='left');d['baseline_evaluable']=d.feature_id.notna();assert d.baseline_leading_edge.sum()==19
d.to_csv(R/'tables/MYC_all200_classification_and_baseline.csv',index=False)
delta=pd.read_csv(B/'patient_deltas_all_tested.csv');delta[delta.feature_id.isin(genes)].to_csv(R/'tables/MYC_patient_deltas_baseline.csv',index=False)
summary=d.groupby('category').agg(defined=('gene','size'),evaluable=('baseline_evaluable','sum'),leading_edge=('baseline_leading_edge','sum'),gene_q05=('q_BH_all',lambda s:(s<.05).sum())).reset_index();summary.to_csv(R/'tables/MYC_classification_summary.csv',index=False)
rib=d.loc[d.category=='ribosomal_structural','gene'].tolist();(R/'inputs/MYC_structural_genes.json').write_text(json.dumps(rib),encoding='utf-8')
lib=pd.read_csv(B/'library_QC.csv');v=np.log2(lib.median_cell_full_gene_UMI);lib['depth_covariate']=v-v.groupby(lib.patient_unit).transform('mean');g=(lib.group=='A').astype(float).values;patients=pd.get_dummies(lib.patient_unit,dtype=float).values;X=np.column_stack([patients,g,lib.depth_covariate]);X0=X[:,:-1];c=lib.depth_covariate.values;res=c-X0@np.linalg.lstsq(X0,c,rcond=None)[0]
diagnostic=dict(covariate='Within-patient centered log2 median single-cell full-gene UMI',reason='One interpretable cell-level RNA-content/detection proxy, distinct from aggregate TMM library offsets; nGene/cell count descriptive only',rank=int(np.linalg.matrix_rank(X)),columns=X.shape[1],residual_df=len(lib)-X.shape[1],covariate_VIF=float(sum(c*c)/sum(res*res)),condition_number=float(np.linalg.cond(X)),retain_baseline_filter=True,retain_baseline_TMM_offsets=True,fit_count=1,downsampling=False,nonribosomal='Remove predefined structural class only; keep all 530 ranked nondefinition genes; paired two-set GSEA sensitivity family',limitations='Adjustment may remove biological RNA-content differences; observational sensitivity, not correction to truth')
assert diagnostic['rank']==18 and diagnostic['residual_df']==14
lib.to_csv(R/'tables/depth_covariate_design_diagnostics.csv',index=False);(R/'inputs/SENSITIVITY_FREEZE.json').write_text(json.dumps(diagnostic,indent=2),encoding='utf-8')
(R/'reports/STAGE_01_ANNOTATION_AND_COVERAGE.md').write_text('# MYC拆解与覆盖：完成\n\n全部200成员按UniProt GO/功能分类，先分类再合并旧统计；PHB→PHB1仅注释映射，原集合不改。完整200行、原19 leading-edge、40个可评成员和患者方向均保留。分类含多功能/边界说明，不代表互斥生物功能。\n\n'+summary.to_string(index=False)+'\n\nGSE246315：既有IL7R-naive背景11对，A792/B839，可继续。GSE253903 C1：4对，A44/B72；原fit_base要求至少5残差自由度，当前仅3，故不拟合、不放宽门槛。\n\n深度敏感性已在看新模型前冻结：仅加患者内中心化log2单细胞中位UMI，rank18/df14，VIF %.4f；原539归一化拟合上下文、530检验背景与TMM offset不变。不同时加nGene/核糖体比例，不抽稀。\n'%diagnostic['covariate_VIF'],encoding='utf-8')
(R/'receipts/PROGRESS.json').write_text(json.dumps(dict(status='ANNOTATION_COVERAGE_COMPLETE_ENVIRONMENT_PREPARING',step1='COMPLETE',step2='DESIGN_FROZEN_NOT_FIT',step3a='SUPPLEMENT_DOWNLOADED',step3b='11_PAIRS_READY_ENVIRONMENT_PENDING',baseline_models_rerun=0),indent=2),encoding='utf-8')
print(summary.to_string(index=False));print(diagnostic)
