"""Join accepted descriptive evidence; never calculate new expression scores or tests."""
from pathlib import Path
import json,hashlib,datetime,os
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01';T=RUN/'tables'
OLD=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01';IR=OLD.parent/'m1_ir1'
inputs=[]
def read(p):
 p=Path(p);b=p.read_bytes();inputs.append(dict(path=str(p),bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
 return pd.read_csv(p,float_precision='round_trip')
def put(n,d):
 p=T/(n+'.csv');assert not p.exists();d.to_csv(p,index=False,na_rep='NA')
def js(x):return json.dumps(x,ensure_ascii=False,allow_nan=False,default=lambda x:int(x) if hasattr(x,'item') else str(x))
can=read(IR/'summaries/canonical_cluster_summary.csv');pair=read(IR/'pairs/same_cell_pair_descriptions.csv')
prog=read(OLD/'tables/existing_program_cluster_distributions.csv');unit=read(OLD/'tables/existing_program_unit_distributions.csv')
src=read(OLD/'tables/source_concentration.csv');anchor=read(OLD/'tables/descriptive_anchor.csv')
hist=read(OLD/'tables/historical_positive_HVG_markers.csv');ledger=read(IR/'tables/feature_test_ledger.csv')
dictionary=read(ROOT/'results/tables/atlas_CD8_state01_marker_program_dictionary.csv')
assert len(anchor)==16323 and anchor.barcode.is_unique and len(pair)==88 and len(can)==2046
joined=ledger.merge(hist[['cluster','gene','avg_log2FC','pct.1','pct.2']],on=['cluster','gene'],how='left',validate='one_to_one')
joined['canonical_source']=str(IR/'summaries/canonical_cluster_summary.csv');joined['meaning']='Preselected canonical description vs legacy HVG returned-positive evidence; neither is independent validation; no new DE'
put('canonical_vs_hvg_evidence_ledger',joined)
paper=[
('Liu2023_Tex_parent','10.1016/j.ccell.2023.09.011','PDF p5 / printed1855 Results Distinct CD8+ Tex populations; p27/e7 Classification of Tex cells for validation set','ESCC肿瘤、PD-1治疗；先定义多checkpoint CD8 Tex父群，再比较SPRY1/XAF1','有前体/terminal外部程序比、推断轨迹、IHC/临床与实验支持；不是单TCF7','冠脉当前群不能沿用肿瘤父群、治疗反应或四基因AND门；轨迹不是直接命运追踪'),
('Liu2023_program_validation','10.1016/j.ccell.2023.09.011','PDF p5 Results; p6 Fig2C-D; p26/e6 Gene signature calculation; p27/e7','SPRY1相对XAF1的前体/terminal程序比较；validation intratumor Tex','PDCD1/HAVCR2/LAG3组合、外部signature与独立肿瘤证据不同层次','SPRY1不在93gene canonical，当前原值NOT_EVALUATED；历史HVG正返回不能替代该论文signature或本项目蛋白验证'),
('Andreatta2021_naive_EM','10.1038/s41467-021-23324-4','PMC8137700 Par8-Par9; Results A cross-study reference atlas; Fig1d-f','原参考16803 mouse αβ T cells/25样本；含naive-like及early-activation','naive-like Tcf7/Ccr7；EM Tcf7/granzymes尤其Gzmk；Pdcd1低至中等','原mouse标签不是2023human v1标签；TCF7/GZMK不能特异区分普通memory与目标'),
('Andreatta2021_precursor_terminal','10.1038/s41467-021-23324-4','PMC8137700 Par9 Fig1d-f; Par27-Par29 Fig8','mouse TIL参考及human肿瘤投影实例，不是后来human v1训练验证','Tpex多基因memory/checkpoint组合，相比Tex较低cytotoxic；human病例还有TCR/组织关联','描述相容不等于抗原特异或功能确证；不移植论文准确率/推断概率'),
('Cai2022_protein_parent','10.1038/s41467-022-35281-7','PMC9729230 Par10 Fig2a-b; Par14 Fig3a-d','HCV dextramer-positive CD8，抗原特异、纵向、index-sorting蛋白','PD1/CD127蛋白定义TEX/TMEM/TEFF/TML/TPINT；1603单细胞结合蛋白/TCR','不得把蛋白high/int/low变成RNA检测或rank阈值；冠脉没有相同抗原/时序框架'),
('Cai2022_competing_memory_activation','10.1038/s41467-022-35281-7','PMC9729230 Par16-Par18 Fig3f / Supplementary Fig6-8; Par21-Par22','已知抗原特异群内存在RNA/蛋白/克隆异质性','TPINT/TML保留TCF7/IL7R/AP1，且与effector及resting naive/memory签名交叠；激活与前体描述并非绝对互斥','AP1、checkpoint、cytotoxic不是单独身份判据；IFNG RNA、IFNγ ELISpot和ISG程序不同量')]
put('paper_definition_evidence',pd.DataFrame(paper,columns=['evidence_id','doi','source_anchor','parent_population','paper_evidence_paraphrase','project_limit']))
specs={
 'naive_Tcm':(['TCF7','CCR7','SELL','IL7R','LEF1'],['naive_Tcm','memory_preserving_candidate'],('IL7R','CCR7'),'Andreatta2021_naive_EM;Cai2022_protein_parent'),
 'ordinary_memory':(['IL7R','GZMK','GZMA','CCL5','TCF7'],['GZMK_transitional','memory_preserving_candidate'],('IL7R','GZMK'),'Andreatta2021_naive_EM;Cai2022_competing_memory_activation'),
 'activation_associated_memory':(['FOS','JUN','CD69','HLA-DRA','PDCD1'],['immediate_early_stress','activation_HLAII'],('TCF7','PDCD1'),'Cai2022_competing_memory_activation;Andreatta2021_naive_EM'),
 'precursor_exhaustion_related':(['TCF7','LEF1','IL7R','PDCD1','TOX','TIGIT','HAVCR2','CTLA4'],['activation_dysfunction_context','memory_preserving_candidate'],('TCF7','TOX'),'Liu2023_Tex_parent;Andreatta2021_precursor_terminal;Cai2022_protein_parent')}
working=[
 '保留GZMK memory/effector背景；普通memory是充分竞争解释，尚无目标特异证据。',
 '保留GZMK/cytotoxic transition；memory与effector混合，不以历史单marker升级身份。',
 '保持unresolved activation-like；已有TCF7/checkpoint技术共检，但GZMK/HLAII背景与来源依赖未解除。',
 '保留GZMK memory/effector及既有HLAII-rich overlay；现有程序不要求每个overlay均在所有细胞高表达。',
 '保持unresolved activation/metabolic-like；GSE198750集中且多数working-unit未知，不能写跨donor稳健。',
 '保留GZMK memory/effector及immediate-early activation；激活背景可解释同RNA信号。',
 '保留naive/Tcm-like；普通naive/Tcm竞争最突出，TCF7高或少量checkpoint共检不足以升级目标。',
 '保留cytotoxic-like与NK-associated边界；强effector背景不是独立NK污染证明，也不是terminal exhaustion确证。',
 '保留conventional CD8 background unresolved + cycling overlay；cycling不是lineage或前体耗竭排除条件。',
 '保留GZMK-like activation/stress；异质memory解释保留，没有独立目标验证。',
 '保留conventional CD8 background unresolved + IFN-high overlay；ISG不是IFNγ功能输出或独立身份。']
rows=[];summaries=[]
for cl in range(11):
 n=int(src.loc[src.cluster==cl,'n_cells'].iloc[0]);s=src[src.cluster==cl].iloc[0];a=anchor[anchor.cluster==cl].iloc[0]
 pr=prog[prog.cluster==cl].set_index('feature');cp=can[(can.cluster==cl)&(can.layer=='counts')].set_index('gene')
 hp=hist[hist.cluster==cl].sort_values('avg_log2FC',ascending=False).head(6)
 boundary={g:dict(n_detected=int(cp.loc[g,'n_detected']),n_measured=int(cp.loc[g,'n_measured']),fraction=float(cp.loc[g,'detection_fraction'])) for g in ['GZMB','GNLY','MKI67','TOP2A','IFIT1','ISG15']}
 allpairs=pair[pair.cluster==cl][['gene_a','gene_b','n_total','n_pair_measured','n_both_detected','joint_detected_fraction']].to_dict('records')
 summaries.append(dict(cluster=cl,n=n,frozen_label=a.cd8_broad_annotation_reviewed_v1,frozen_state=a.cd8_state_reviewed_v1,working_interpretation=working[cl],largest_dataset=s.largest_dataset,largest_dataset_fraction=s.largest_dataset_fraction,unknown_unit_cells=int(s.unknown_unit_cells),known_units=int(s.known_units),all_8_technical_pairs=js(allpairs),boundary=js(boundary),independent_validation='NA_NOT_ESTABLISHED',status='DESCRIPTIVE_NOT_ANNOTATION'))
 for exp,(genes,programs,pa,refs) in specs.items():
  vals=[]
  for g in genes:
   z=cp.loc[g];d=can[(can.cluster==cl)&(can.gene==g)&(can.layer=='data')].iloc[0]
   vals.append(dict(gene=g,n_detected=int(z.n_detected),n_measured=int(z.n_measured),fraction=float(z.detection_fraction),counts_mean=float(z['mean']),data_mean=float(d['mean']),key=f'cluster={cl};gene={g};layer=counts/data'))
  ps=[dict(program=x,median=float(pr.loc['score_'+x,'median']),q25=float(pr.loc['score_'+x,'q25']),q75=float(pr.loc['score_'+x,'q75']),n=int(pr.loc['score_'+x,'n_measured']),scale=str(pr.loc['score_'+x,'scale'])) for x in programs]
  p=pair[(pair.cluster==cl)&(pair.gene_a==pa[0])&(pair.gene_b==pa[1])].iloc[0]
  h=hist[(hist.cluster==cl)&hist.gene.isin(genes)][['gene','avg_log2FC','pct.1','pct.2']].to_dict('records')
  u=unit[(unit.cluster==cl)&unit.feature.isin(['score_'+x for x in programs])]
  urows=[dict(program=x,known_unit_rows=len(u[u.feature=='score_'+x]),median_min=float(u.loc[u.feature=='score_'+x,'median'].min()),median_max=float(u.loc[u.feature=='score_'+x,'median'].max())) for x in programs]
  if exp=='naive_Tcm':
   interpretation='强普通naive/Tcm竞争背景' if cl==6 else '保留部分naive/memory成分解释；不能把零检测或较低群均值作为逐细胞排除'
  elif exp=='ordinary_memory':interpretation='GZMK/IL7R及既有程序支持memory竞争解释；细胞毒/激活覆盖可共存'
  elif exp=='activation_associated_memory':interpretation='激活/HLAII/AP1为可竞争的同RNA解释，尤其C2/4/5/9；其他群亦不能仅凭checkpoint排除近期激活'
  else:interpretation='群内共检已取得，但为技术检测而非阳性身份；多基因memory/checkpoint相容性不足以排除普通memory/activation，未获功能或独立来源确证'
  specific='; '.join(f"{v['gene']} {v['n_detected']}/{v['n_measured']}({v['fraction']:.3f})" for v in vals[:3])+f"; {pa[0]}+{pa[1]}={int(p.n_both_detected)}/{int(p.n_pair_measured)}; "+interpretation
  rows.append(dict(cluster=cl,explanation=exp,n=n,frozen_label=a.cd8_broad_annotation_reviewed_v1,frozen_state=a.cd8_state_reviewed_v1,canonical_quantitative=js(vals),canonical_table=str(IR/'summaries/canonical_cluster_summary.csv'),historical_HVG_positive=js(h),historical_HVG_top_context=js(hp[['gene','avg_log2FC']].to_dict('records')),historical_source=str(OLD/'tables/historical_positive_HVG_markers.csv'),HVG_limit='positive-only; no complete tested/nonsignificant universe; nonreturn not absence',pair=f'{pa[0]}+{pa[1]}',pair_both=int(p.n_both_detected),pair_denominator=int(p.n_pair_measured),pair_n_total=n,pair_scope='original counts>0 technical detection only; no cell selection',pair_source=str(IR/'pairs/same_cell_pair_descriptions.csv'),programs=js(ps),program_source=str(OLD/'tables/existing_program_cluster_distributions.csv'),unit_program_context=js(urows),unit_source=str(OLD/'tables/existing_program_unit_distributions.csv'),largest_dataset=s.largest_dataset,largest_dataset_fraction=s.largest_dataset_fraction,known_units=int(s.known_units),unknown_unit_cells=int(s.unknown_unit_cells),source_scope='known working units only; unknown retained; not independent donors',source_table=str(OLD/'tables/source_concentration.csv'),paper_evidence_ids=refs,paper_anchor_lookup='paper_definition_evidence.csv:evidence_id',evidence_status='COMPETING_DESCRIPTION' if exp!='precursor_exhaustion_related' else 'COMPATIBILITY_NOT_CERTIFICATION',interpretation=specific,terminal_cycling_IFN_boundary=js(boundary),definition_associated='127/473 and prior selection programs fixed; no rule recomputation; these genes/programs may overlap prior selection',same_RNA_supplemental='canonical/8pairs + existing programs; not independent repeats',same_source_other_modality='Existing ADT coverage only; no new cluster protein effects or independent validation',truly_independent_source='NA_NOT_ESTABLISHED',missing_evidence='CXCL13/TRAV1-2 absent canonical feature; SPRY1 canonical NOT_EVALUATED; no matched antigen/longitudinal functional proof',allowed_working_interpretation=working[cl]))
put('cluster_literature_evidence',pd.DataFrame(rows));put('cluster_state_summary',pd.DataFrame(summaries))
special=hist[hist.gene=='SPRY1'][['cluster','gene','avg_log2FC','pct.1','pct.2']].copy();special['status']='HISTORICAL_HVG_ONLY; canonical NOT_EVALUATED; not new target evidence';put('SPRY1_historical_scope_note',special)
# Name-only feature comparisons, no expression reads.
B=RUN/'logs/transport03/snapshot/body';rf=read(B/'reference_features.csv')
catalog=read(IR/'interface_revision02/staging/remote/I1/bundle/RNA_feature_catalog.csv');hvg=read(IR/'interface_revision02/staging/remote/I1/bundle/HVG_full_list.csv')
sets={'project_all_features':set(catalog.iloc[:,0].astype(str)),'project_original_HVG':set(hvg.iloc[:,0].astype(str)),'canonical93':set(can.gene)}
for p,g in dictionary.groupby('program'):sets['program:'+p]=set(g.marker)
coverage=[]
for assay,g in rf.groupby('assay'):
 names=set(g.feature)
 for name,features in sets.items():coverage.append(dict(reference_assay=assay,feature_set=name,requested_n=len(features),present_n=len(features&names),coverage=len(features&names)/len(features),missing=';'.join(sorted(features-names)),rule='exact feature name match only; no query expression/projection; full requested denominator'))
put('reference_feature_coverage',pd.DataFrame(coverage))
md=read(B/'reference_public_metadata.csv');cov=[]
for field in ['SampleLabel','SampleID','GEO_RNA','Tissue','Sample']:
 for (label,value),g in md.groupby(['functional.cluster',field],dropna=False):cov.append(dict(label=label,source_field=field,source_value=value,n=len(g),unit_semantics='public source metadata value; not validated independent donor'))
put('reference_label_source_coverage',pd.DataFrame(cov))
put('reference_label_counts',md.groupby('functional.cluster',dropna=False).size().reset_index(name='n'))
sources=md.groupby(['SampleLabel','SampleID','GEO_RNA','Tissue','Sample'],dropna=False).size().reset_index(name='n')
sources['sample_semantics']='SampleLabel sequencing/input unit; Sample author harmonized patient-like label, not independently verified donor'
sources['unexported_fields']='Cohort/Type/Sorted exist in object inventory but values not exported; not object-missing; no re-read'
put('reference_source_manifest',sources)
with (RUN/'A/input_reads.json').open('x',encoding='utf-8') as f:json.dump(inputs,f,indent=2)
with (RUN/'A/execution_receipt.json').open('x') as f:json.dump(dict(pid=os.getpid(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),rows_A=len(rows),clusters=11,project_RDS_reads=0,reference_reads_in_this_script=0,new_scores=0,new_tests=0),f,indent=2)
print('A 44 rows/11 clusters; name-only coverage and reference metadata tables generated')
