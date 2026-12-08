"""Read existing small result tables; assemble evidence without scientific recomputation."""
from pathlib import Path
import csv,json,hashlib,os,re
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'reports/planning/PUBLICATION_EVIDENCE_REVIEW_20261017_v1'
SOURCES={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def register(path):
 p=ROOT/path;assert p.is_file(),path
 SOURCES.setdefault(path,{'path':path,'bytes':p.stat().st_size,'sha256_before':sha(p)})
 return p
def read(path):return list(csv.DictReader(register(path).open(encoding='utf-8-sig',newline='')))
def jsread(path):return json.loads(register(path).read_text('utf-8-sig'))
def save(path,rs):
 with path.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rs[0]));w.writeheader();w.writerows(rs)
def write(path,s):path.write_text(s,encoding='utf-8')

refs=[
('S01','发现端患者配对DE','reports/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_integrated_report_v1.md'),
('S02','循环定义边界表','results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_evidence_circularity_boundary_v1.csv'),
('S03','U参照敏感性正式验收','reports/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_controller_acceptance_v1.md'),
('S04','发现端固定41程序','reports/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_executor_evidence_v1.md'),
('S05','实验分选竞争参照','reports/HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01_executor_evidence_v1a.md'),
('S06','Cai实验表型及19基因参照比较','reports/HUMAN-GSE196330-FIXED19-AUTHOR-BENCHMARK-01_completion_v2.md'),
('S07','Q2解释补正和蛋白背景','reports/HUMAN-FIXED19-AUDIT-INTERPRETATION-CORRECTION-20261015_v1.md'),
('S08','GSE246315基因层复现验收','reports/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_controller_acceptance_v1.md'),
('S09','GSE246315程序复现','reports/HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01_executor_evidence_v1.md'),
('S10','GSE314596 RNA实证','results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/GSE314596_EVIDENCE_REPORT.md'),
('S11','GSE314596分支实际汇总','results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/tables/branch_summary.csv'),
('S12','GSE314596蛋白RNA入口','results/HUMAN_GSE314596_ADT_RNA_01_v1/README.md'),
('S13','A对B蛋白实际效应','results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/AB_protein_key_contrasts.csv'),
('S14','蛋白组与RNA程序','results/HUMAN_GSE314596_ADT_RNA_01_v1/reports/03_RNA_PROTEIN_PROGRAMS.md'),
('S15','旧CITE六患者证据','results/HUMAN_CD8_ADT_CAI_02_v1/HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md'),
('S16','GSE314596 DPT实证','results/HUMAN_GSE314596_PAGA_DPT_01_v1/reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md'),
('S17','六组合候选DPT摘要','results/HUMAN_GSE314596_PAGA_DPT_01_v1/tables/independent_candidate_DPT_summary.csv'),
('S18','旧GSE253903 DPT实证','reports/HUMAN-CD8-PAGA-DPT-01_executor_evidence_v1.md'),
('S19','Cai S7a方法笔记','reports/HUMAN-CAI2022-S7A-METHOD-REVIEW-01_method_review_and_plan_v1.md'),
('S20','PRDM1/Tpex及来源论文笔记','reports/HUMAN-FIXED19-BIOLOGICAL-MEANING-AND-NOVELTY-REVIEW-01_literature_comparison_v1.md'),
('S21','Pauli原研究组织与来源核查','reports/HUMAN-GSE247238-GSE294291-PAIRED-CD8-FEASIBILITY-01_review_v1.md'),
('S22','Pauli已完成五患者组织配对','reports/HUMAN-GSE247238-GSE294291-PAIRED-MEMORY-PROGRAM-01_executor_evidence_v1.md'),
('S23','Pauli当前临床结果','results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/RESULTS.md'),
('S24','Pauli全部临床统计','results/HUMAN_PAULI_CLINICAL_01_v1/run01/tables/all_8_tests_with_BH.csv'),
('S25','最新临床证据总览','reports/clinical_overview/CLINICAL_RESULTS_REVIEW_20261017_v1/INITIAL_ASSESSMENT.md'),
('S26','Fan待数据等交接原文，仅状态来源','reports/planning/HUMAN_CLINICAL_RESOURCE_NEXTSTEP_20261017_v1/USER_ROADMAP_20261017.md')]
for _,_,p in refs:register(p).read_text('utf-8-sig')
register('PROJECT_CURRENT.md').read_text('utf-8-sig');register('STATUS.md')
source_md='# 实际读取来源\n\n报告沿用既有执行/验收证据，不声称本轮重跑或重新审计原矩阵。S26是统筹交接归档，Fan数字和邮件状态仍待独立核验。历史待做字段以较新完成回执为准。\n\n'
for i,title,path in refs:
 rel=os.path.relpath(ROOT/path,OUT).replace('\\','/')
 source_md+=f'- **{i} {title}**：[原文件]({rel})；项目内路径 `{path}`。\n'
source_md+='\n所有额外原始结果表、配置、已读代码及哈希见 SOURCE_MANIFEST.csv。目录内表格为原值连接/摘录、集合成员检查与已有覆盖数清点；未新算DE、GSEA、评分、P或q。\n'
write(OUT/'SOURCES.md',source_md)

spec=jsread('results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json')
defs=set(spec['memory8']+spec['effector4']+spec['cytotoxic4']);assert len(defs)==16
definition=read('results/HUMAN_GSE253903_CAI41_PROGRAM_ANALYSIS_01_v1/inputs/definition.csv')
defs25={x['gene'] for x in definition};assert defs<=defs25
orig=read('results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv');orig={x['feature_id']:x for x in orig}
ext=read('results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv');ext={x['source_feature_id']:x for x in ext}
new=read('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/tables/P16_fixed19_complete.csv')
classes={
 'RUNX3':'已知T细胞分化语境；非新调控因果证据', 'RPS8':'核糖体相关；非直接定义但不证明翻译速率/自我更新',
 'CD247':'TCR复合体/谱系相关；不是新谱系证据','XCL2':'效应相关趋化因子；与预期低效应相容',
 'XCL1':'效应相关趋化因子；与预期低效应相容','RGS1':'活化/迁移语境；候选附加关联但不具状态特异性',
 'ITM2C':'不能从本项目结果赋予特异机制；外部覆盖受限','HOPX':'已知分化语境；非新身份证据',
 'GZMA':'效应/细胞毒相关；虽非直接定义但与预期梯度相容','NSA2':'核糖体发生相关；附加线索而非机制',
 'HLA-DRB1':'免疫激活/HLA-II语境；不能直接等同耗竭或呈递功能','LDHB':'代谢相关；附加线索而非代谢功能实证',
 'CD63':'广泛膜/溶酶体语境；不具候选特异性','TRAC':'TCR/谱系相关；不可作新身份佐证',
 'CCL4':'效应/激活相关；预期梯度相容且参照敏感','KLF2':'静息/循环归巢相关；并非跨三队列一致的新特征',
 'CST7':'效应相关；最强复现之一但仍与普通效应梯度相容','LGALS1':'广泛免疫活化/调节语境；无机制特异性',
 'APOBEC3G':'免疫效应/抗病毒语境；不能由表达证明特异功能'}
grows=[]
for x in new:
 key=x['source_feature_id'];a=orig[key];b=ext[key];gene=x['source_symbol']
 grows.append({'gene':gene,'feature_id':key,'in_AB16':gene in defs,'in_excluded25':gene in defs25,'biological_context_interpretation_not_new_test':classes[gene],
  'contrast_all_cohorts':'A+B minus same-patient non-AB; NOT A minus B',
  'GSE253903_background':'C1 mixed memory/Tcm activation','GSE253903_n_patients':7,'GSE253903_log2FC':a['logFC'],'GSE253903_P':a['PValue'],'GSE253903_q853':a['FDR'],
  'GSE246315_background':'author IL7R-naive adapted','GSE246315_n_patients':8,'GSE246315_log2FC':b['P8_logFC'],'GSE246315_P':b['P8_PValue'],'GSE246315_q853':b['P8_FDR_fixed853'],'GSE246315_reason':b['reason'],
  'GSE314596_background':'cluster6 naive_Tcm_like','GSE314596_n_patients':16,'GSE314596_log2FC':x['logFC'],'GSE314596_P':x['PValue'],'GSE314596_q853':x['FDR_fixed853'],'GSE314596_reason':x['reason']})
assert len(grows)==19 and not any(x['in_AB16'] or x['in_excluded25'] for x in grows)
save(OUT/'fixed19_three_cohort_original_effects.csv',grows)

paths=[
 'results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_fgsea41_complete_results_v1.csv',
 'results/tables/HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01_P8_all41_with_denominators_v1.csv',
 'results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/tables/P16_all41_complete.csv']
ps=[{x['pathway']:x for x in read(p)} for p in paths];assert set(ps[0])==set(ps[1])==set(ps[2])
sets=jsread('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/inputs/gene_sets41.json')
rank0=read('results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_rank_input_v1.csv')
rank2=read('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/remote/programs/P16/rank_input.csv')
rank_symbols=[{x['submitted_symbol'] for x in rank0},{x['source_symbol'] for x in rank2}]
assert not any(s&defs25 for s in rank_symbols)
prows=[]
for name,a in ps[0].items():
 b=ps[1][name];c=ps[2][name]
 if any(t in name for t in ['cytotoxic','CD8+.EM','NK','NKT','MAIT','Effector.memory','CD8+.TRM']):note='主要是已知效应/记忆相关梯度；名称不定义谱系'
 elif 'MYC' in name:note='潜在附加翻译/RNA处理线索；246315未显著；不证明MYC活性/干性'
 elif 'Progenitor' in name:note='未提供一致Tpex特异支持；314596反向，完整报告'
 elif any(t in name for t in ['INTERFERON','PD_1','exhaustion','Central.memory','ANTIGEN','PROTEASOME']):note='免疫响应/活化/加工关联；参照、覆盖及共享成员限制独特性'
 else:note='补充程序情境；未证明超出常见状态或独立功能机制'
 r={'pathway':name,'core17':c['core17'],'context_interpretation_not_new_test':note,'whole_set_AB16_overlap':';'.join(sorted(set(sets[name])&defs)),
 'actual_rank_AB16_overlap_253903':';'.join(sorted(set(sets[name])&rank_symbols[0]&defs)) or 'NONE',
 'actual_rank_AB16_overlap_314596':';'.join(sorted(set(sets[name])&rank_symbols[1]&defs)) or 'NONE'}
 for cohort,z in [('GSE253903',a),('GSE246315',b),('GSE314596',c)]:
  r.update({cohort+'_NES':z['NES'],cohort+'_P':z['pval'],cohort+'_q_all':z.get('padj_all',z.get('FDR','NA')),cohort+'_q_core17':z.get('padj_discovery17','NA_NOT_SEPARATE_IN_DISCOVERY'),cohort+'_size':z['size'],cohort+'_leadingEdge':z['leadingEdge']})
 prows.append(r)
save(OUT/'all41_three_cohort_original_effects.csv',prows)
coverage=read('results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/tables/background_patient_ABCU_coverage.csv')
for x in coverage:
 # Planning arithmetic only: apply the previous asymmetric 5/10 coverage convention to a proposed contrast.
 x['DRAFT_A_ge5_B_ge10_not_authorized_model']=int(x['A'])>=5 and int(x['B'])>=10
save(OUT/'cluster6_existing_AB_coverage_and_draft_gate.csv',coverage)
draft=[x for x in coverage if x['DRAFT_A_ge5_B_ge10_not_authorized_model']]
draft_summary={'patients':len(draft),'A_cells':sum(int(x['A']) for x in draft),'B_cells':sum(int(x['B']) for x in draft),'patients_list':[x['patient_unit'] for x in draft]}
save(OUT/'AB_protein_original_contrasts.csv',read(refs[12][2]))

# Concise table for the focused decision; display exact stored values rounded only in prose.
def f(x):
 if x=='':return 'NA'
 try:return f'{float(x):.4g}'
 except:return x
sel=['GZMA','CST7','CCL4','HLA-DRB1','RGS1','RPS8','NSA2','LDHB','KLF2']
txt='|基因|253903 log2FC / P / q853|246315 log2FC / P / q853|314596 log2FC / P / q853|\n|---|---|---|---|\n'
for gene in sel:
 x=next(z for z in grows if z['gene']==gene)
 txt+='|'+gene+'|'+'|'.join(' / '.join(f(x[c+'_'+k]) for k in ['log2FC','P','q853']) for c in ['GSE253903','GSE246315','GSE314596'])+'|\n'
write(OUT/'KEY_GENE_VALUES.md',txt)
txt='|程序|253903 NES / P / 全集q|246315 NES / P / 主q / 全集q|314596 NES / P / 主q / 全集q|\n|---|---|---|---|\n'
for name in ['CD8+.cytotoxic','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_MYC_TARGETS_V1','Central.memory','Progenitor.exhausted','REACTOME_ANTIGEN_PROCESSING_CROSS_PRESENTATION','REACTOME_PD_1_SIGNALING']:
 x=next(z for z in prows if z['pathway']==name)
 txt+='|'+name+'|'
 for c in ['GSE253903','GSE246315','GSE314596']:
  keys=['NES','P','q_all'] if c=='GSE253903' else ['NES','P','q_core17','q_all']
  txt+=' / '.join(f(x[c+'_'+k]) for k in keys)+'|'
 txt+='\n'
write(OUT/'KEY_PROGRAM_VALUES.md',txt)
checks={'utc':datetime.now(timezone.utc).isoformat(),'scope':'read-only evidence synthesis and proposal; no new scientific calculation','fixed19_rows':19,'all41_rows':41,'AB16':sorted(defs),'excluded25_contains_all16':True,'fixed19_overlaps_AB16_or_excluded25':False,'actual_discovery_and_314596_rank_overlap_excluded25':False,'draft_coverage_from_existing_counts_only':draft_summary,'new_DE_or_GSEA_or_scores_or_P_or_q':False,'new_model_executed':False,'raw_expression_opened':False,'server_connected':False,'email_checked':False,'literature_web_access_limitations':['PMC12490039 and PMC12520982 returned browser/reCAPTCHA pages; no bypass or retry','Pauli DOI publisher open returned tool internal error; used local notes; no repeat download','Exact identifier search returned unrelated results; discarded, not used as evidence']}
for p,x in SOURCES.items():
 x['sha256_after']=sha(ROOT/p);x['unchanged']=x['sha256_before']==x['sha256_after']
assert all(x['unchanged'] for x in SOURCES.values())
checks['protected_files']=len(SOURCES);checks['protected_files_unchanged']=True
save(OUT/'SOURCE_MANIFEST.csv',list(SOURCES.values()))
write(OUT/'READ_ONLY_RECEIPT.json',json.dumps(checks,ensure_ascii=False,indent=2))
print(json.dumps(checks,ensure_ascii=False))
