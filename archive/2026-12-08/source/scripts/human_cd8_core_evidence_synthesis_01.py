"""Read frozen summary outputs only. No fitting, scores, new P values, or network.
Run from project root: python scripts/human_cd8_core_evidence_synthesis_01.py
"""
from pathlib import Path
from datetime import datetime, timezone
import json, hashlib, html, os, sys, platform
os.environ.setdefault('OMP_NUM_THREADS','1')
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/HUMAN_CD8_CORE_EVIDENCE_SYNTHESIS_01_v1'
for sub in ['tables','figures','reports','receipts']:(OUT/sub).mkdir(parents=True,exist_ok=True)
B='results/HUMAN_GSE314596_A_VS_B_RNA_01_v1/'
M='results/HUMAN_CD8_MYC_VALIDATION_01_v1/'
P='reports/planning/PUBLICATION_EVIDENCE_REVIEW_20261017_v1/'
R='results/HUMAN_GSE314596_FROZEN_AB_PROGRAM_01_v1/analysis01/'
SOURCES={}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def register(s):
 p=ROOT/s
 if s not in SOURCES:SOURCES[s]={'path':s,'bytes':p.stat().st_size,'sha256_before':sha(p)}
 return p
def read(s):return pd.read_csv(register(s),encoding='utf-8-sig')
def txt(s):return register(s).read_text('utf-8-sig')
def save(df,name):df.to_csv(OUT/'tables'/name,index=False,encoding='utf-8-sig',na_rep='NA')
def write(name,s):(OUT/name).write_text(s,encoding='utf-8')
def fmt(x):
 if pd.isna(x):return 'NA'
 return f'{x:.6g}' if isinstance(x,(float,np.floating)) else str(x)
def htable(df):return '<div class="scroll">'+df.to_html(index=False,escape=True,na_rep='NA',float_format=lambda x:f'{x:.5g}',border=0)+'</div>'
def link(s,label=None):return f'<a href="{html.escape(s)}">{html.escape(label or s)}</a>'
def src(s):return link(os.path.relpath(ROOT/s,OUT).replace('\\','/'),s)

# Environment preflight: synthetic only, before any research summary read.
t=pd.DataFrame({'gene':['x','y'],'v':[1.,-1.]});u=pd.DataFrame({'gene':['y','z'],'w':[2.,3.]})
assert len(t.merge(u,how='outer',on='gene'))==3
assert np.sign(-1.)==-1
fig,ax=plt.subplots();ax.plot([0,1],[0,1]);fig.savefig(OUT/'receipts/synthetic_plot.png');plt.close(fig)
write('receipts/ENVIRONMENT_PREFLIGHT.json',json.dumps({'status':'PASS','utc':datetime.now(timezone.utc).isoformat(),'python':sys.version,'executable':sys.executable,'pandas':pd.__version__,'numpy':np.__version__,'matplotlib':matplotlib.__version__,'platform':platform.platform(),'installations':[],'workers':1,'reason_serial':'Small table joins and drawing; no large objects or scientific fitting.','synthetic_outer_join_and_plot':True},indent=2))

defs=read(B+'inputs/definition.csv');defset=set(defs.gene)
sets=json.loads(txt(B+'inputs/gene_sets41.json'))
g=read(B+'tables/all_tested_gene_effects.csv').rename(columns={'feature_id':'symbol'})
e=read(M+'tables/GSE246315_all_tested_gene_effects.csv')
d=read(M+'tables/depth_all530_gene_effects.csv').rename(columns={'feature_id':'symbol'})
lg=read(B+'tables/all33538_filter_ledger.csv');le=read(M+'tables/GSE246315_all33538_filter_ledger.csv')
assert g.symbol.is_unique and e.symbol.is_unique and len(g)==530 and len(e)==1565
le_by=le.groupby('symbol',dropna=False)
def status314(s):
 v=lg.loc[lg.feature_id.eq(s)]
 if v.empty:return 'NOT_MAPPED'
 if s in defset:return 'DEFINITION_EXCLUDED'
 return 'TESTED' if v.tested.any() else 'LOW_EXPRESSION_NOT_TESTED'
def status246(s):
 v=le.loc[le.symbol.eq(s)]
 if v.empty:return 'NOT_MAPPED'
 if s in defset:return 'DEFINITION_EXCLUDED'
 return 'TESTED' if v.tested.any() else 'LOW_EXPRESSION_NOT_TESTED'
for x,n in [(g,16),(e,11)]:
 x['n_patients']=n
 if 'n_patients_model_direction' not in x:x['n_patients_model_direction']=np.where(x.logFC>0,x.n_patients_positive,x.n_patients_negative)
 x['n_patients_zero']=n-x.n_patients_positive-x.n_patients_negative
 x['definition_gene']=x.symbol.isin(defset)
assert not g.definition_gene.any() and not e.definition_gene.any()
gene_union=pd.DataFrame({'symbol':sorted(set(g.symbol)|set(e.symbol)|defset)})
genes=gene_union.merge(g.add_prefix('GSE314596_'),left_on='symbol',right_on='GSE314596_symbol',how='left').drop(columns='GSE314596_symbol')
genes=genes.merge(e.add_prefix('GSE246315_'),left_on='symbol',right_on='GSE246315_symbol',how='left').drop(columns='GSE246315_symbol')
genes=genes.merge(d.add_prefix('GSE314596_depth_'),left_on='symbol',right_on='GSE314596_depth_symbol',how='left').drop(columns='GSE314596_depth_symbol')
genes['definition_gene']=genes.symbol.isin(defset)
genes['GSE314596_status']=genes.symbol.map(status314);genes['GSE246315_status']=genes.symbol.map(status246)
genes['GSE246315_all_mapped_feature_ids']=genes.symbol.map(le.groupby('symbol').feature_id.agg(';'.join))
genes['GSE246315_unique_symbol_in_input']=genes.symbol.map(le.groupby('symbol').symbol_unique.all())
genes['GSE314596_total_counts']=genes.symbol.map(lg.set_index('feature_id').total_counts)
genes['GSE314596_libraries_above_CPM']=genes.symbol.map(lg.set_index('feature_id').libraries_above_CPM)
genes['GSE246315_depth_status']='NOT_PERFORMED_FOR_A_MINUS_B'
genes['contrast']='A minus B; logFC log2; original separate BH families 530/1565'
genes['comparison_status']=np.select([genes.definition_gene,genes.GSE314596_logFC.isna()|genes.GSE246315_logFC.isna(),genes.GSE314596_logFC*genes.GSE246315_logFC>0],['DEFINITION_NOT_INDEPENDENT','NOT_COMPARABLE','SAME_SIGN'],default='OPPOSITE_SIGN')
save(genes,'A_minus_B_all_genes_union_and_definition.csv')
save(defs,'definition25_annotation.csv');save(lg,'GSE314596_all33538_filter_ledger_original.csv');save(le,'GSE246315_all33538_filter_ledger_original.csv')
for s,out in [(B+'tables/patient_deltas_all_tested.csv','GSE314596_all_gene_patient_deltas_original.csv'),(M+'tables/GSE246315_patient_deltas.csv','GSE246315_all_gene_patient_deltas_original.csv'),(B+'tables/patient_depth_diagnostics.csv','GSE314596_depth_diagnostics_original.csv'),(M+'tables/external_cohort_AB_coverage.csv','external_AB_coverage_original.csv')]:save(read(s),out)

a=read(B+'tables/all41_programs.csv').rename(columns={'q_BH_all':'q_BH'})
x=read(M+'tables/GSE246315_fixed41_programs.csv');dd=read(M+'tables/depth_fixed41_programs.csv')
assert set(a.pathway)==set(x.pathway)==set(dd.pathway)==set(sets)
programs=pd.DataFrame({'pathway':a.pathway})
for co,z,n in [('GSE314596',a,16),('GSE314596_depth',dd,16),('GSE246315',x,11)]:
 z=z.copy();z['coverage_fraction']=z['size']/z.defined_size
 z['evaluation_status']=np.where(z.NES.notna(),'EVALUATED','NA_BELOW_MIN_SIZE_5')
 z['n_patients']=n;z['program_patient_support_status']='NOT_ESTIMATED_IN_ORIGINAL_PROGRAM_MODEL'
 z['source_file']={'GSE314596':B+'tables/all41_programs.csv','GSE314596_depth':M+'tables/depth_fixed41_programs.csv','GSE246315':M+'tables/GSE246315_fixed41_programs.csv'}[co]
 programs=programs.merge(z.add_prefix(co+'_'),left_on='pathway',right_on=co+'_pathway',how='left').drop(columns=co+'_pathway')
programs['comparison_status']=np.select([programs.GSE314596_NES.isna()|programs.GSE246315_NES.isna(),programs.GSE314596_NES*programs.GSE246315_NES>0],['NOT_COMPARABLE','SAME_SIGN'],default='OPPOSITE_SIGN')
programs['GSE246315_depth_status']='NOT_PERFORMED_FOR_A_MINUS_B'
programs['contrast']='A minus B; positive NES=A higher; negative=B higher'
save(programs,'A_minus_B_all41_baseline_depth_external.csv')
# Full membership / leading-edge audit, joining already estimated gene support; no new scores.
members=[]
for co,z,gg in [('GSE314596',a,g),('GSE246315',x,e),('GSE314596_depth',dd,d)]:
 gi=gg.set_index('symbol')
 for row in z.itertuples():
  lead=set(str(row.leading_edge).split(';'))
  for symbol in sets[row.pathway]:
   v=gi.loc[symbol] if symbol in gi.index else None
   members.append({'cohort_analysis':co,'pathway':row.pathway,'symbol':symbol,'definition_gene':symbol in defset,'in_DE_table':v is not None,'in_GSEA_rank':v is not None and not(co=='GSE246315' and symbol=='POLR2J3'),'leading_edge':symbol in lead,'logFC':v.logFC if v is not None else np.nan,'gene_q':v.q_BH_all if v is not None else np.nan,'n_patients_positive':v.get('n_patients_positive',np.nan) if v is not None else np.nan,'n_patients_negative':v.get('n_patients_negative',np.nan) if v is not None else np.nan,'support_note':'Existing gene-level direction counts; NOT a patient-level program test'})
save(pd.DataFrame(members),'all41_members_gene_effects_and_existing_patient_support.csv')
over=[]
for name in ['CD8+.EM','CD8+.cytotoxic','NKT','MAIT']:
 r1=a.set_index('pathway').loc[name];r2=x.set_index('pathway').loc[name]
 common=set(str(r1.leading_edge).split(';')) & set(str(r2.leading_edge).split(';'))
 over.append({'pathway':name,'shared_leading_edge':' ; '.join(sorted(common)),'n_shared':len(common),'note':'overlapping RNA evidence, not independent mechanisms or NKT/MAIT identity'})
save(pd.DataFrame(over),'shared_leading_edges_descriptive.csv')

# Separate A+B minus reference estimand: entire frozen 853 and 41, not only fixed19.
old0=read('results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv')
old1=read('results/tables/HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_P8_fixed853_effects_v1a.csv')
old2=read(R+'tables/P16_fixed853_complete.csv')
o0=old0[old0.primary_family].copy();assert len(o0)==853
ab=o0.rename(columns={'feature_id':'source_feature_id','submitted_symbol':'symbol'})
ab=ab[['source_feature_id','symbol','logFC','PValue','FDR']].rename(columns={k:'GSE253903_'+k for k in ['logFC','PValue','FDR']})
for co,z in [('GSE246315',old1),('GSE314596',old2)]:
 ab=ab.merge(z.add_prefix(co+'_'),left_on='source_feature_id',right_on=co+'_source_feature_id',how='left').drop(columns=co+'_source_feature_id')
ab['contrast']='A+B minus same-patient non-AB in specified background; NOT A minus B'
ab['definition_gene']=ab.symbol.isin(defset)
save(ab,'AB_minus_reference_all853_original_effects.csv')
fixed=read(P+'fixed19_three_cohort_original_effects.csv');save(fixed,'AB_minus_reference_fixed19_original_effects.csv')
op=read(P+'all41_three_cohort_original_effects.csv')
original_program_paths=[('GSE253903','results/tables/HUMAN-GSE253903-CAI41-PROGRAM-ANALYSIS-01_fgsea41_complete_results_v1.csv'),('GSE246315','results/tables/HUMAN-GSE246315-FROZEN41-PROGRAM-REPLICATION-01_P8_all41_with_denominators_v1.csv'),('GSE314596',R+'tables/P16_all41_complete.csv')]
for co,path in original_program_paths:
 original=read(path).set_index('pathway').loc[op.pathway]
 for oldkey,newkey in [('NES','_NES'),('pval','_P'),('size','_size'),('padj_all' if 'padj_all' in original else 'FDR','_q_all')]:
  assert np.allclose(original[oldkey],op[co+newkey],equal_nan=True,rtol=1e-12,atol=0),(co,oldkey)
assert list(op.pathway)==list(programs.pathway)
for co,col in [('GSE253903','GSE253903_FDR'),('GSE246315','GSE246315_FDR_fixed853'),('GSE314596','GSE314596_FDR_fixed853')]:
 lookup=ab.set_index('symbol').loc[fixed.gene]
 assert np.allclose(lookup[col],fixed[co+'_q853'],equal_nan=True,rtol=1e-12,atol=0)
for co,n,c,r,bg in [('GSE253903',7,143,467,'C1 mixed memory/Tcm activation'),('GSE246315',8,1578,636,'author IL7R-naive adapted'),('GSE314596',16,903,399,'cluster6 naive_Tcm_like')]:
 op[co+'_n_patients']=n;op[co+'_candidate_cells']=c;op[co+'_reference_cells']=r;op[co+'_background']=bg
 op[co+'_defined_size']=op.pathway.map(lambda s:len(sets[s]));op[co+'_coverage_fraction']=op[co+'_size']/op[co+'_defined_size']
op['contrast']='A+B minus same-patient non-AB; NOT A minus B'
save(op,'AB_minus_reference_all41_original_effects.csv')
sens=read(R+'tables/five_branch_all41_sensitivity.csv');save(sens,'AB_minus_reference_GSE314596_all41_existing_sensitivities.csv')
save(read(R+'tables/branch_summary.csv'),'AB_minus_reference_GSE314596_branch_denominators.csv')
protein=read('results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/AB_protein_key_contrasts.csv');save(protein,'A_minus_B_protein_existing_contrasts.csv')
for s,out in [('results/HUMAN_GSE314596_CLINICAL_01_v1/tables/all_48_tests_with_BH.csv','clinical_GSE314596_all48_original.csv'),('results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/tables/all_24_indicator_effects.csv','clinical_GSE314596_all24_regressions_original.csv'),('results/HUMAN_PAULI_CLINICAL_01_v1/run01/tables/all_8_tests_with_BH.csv','clinical_Pauli_all8_original.csv')]:save(read(s),out)
notes=[B+'reports/RESULTS.md',M+'reports/RESULTS.md',P+'REVIEW.md',P+'SOURCES.md',R+'GSE314596_EVIDENCE_REPORT.md','results/HUMAN_GSE314596_PAGA_DPT_01_v1/reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md','results/HUMAN_GSE314596_ADT_RNA_01_v1/reports/03_RNA_PROTEIN_PROGRAMS.md','results/HUMAN_CD8_ADT_CAI_02_v1/HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md','reports/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_controller_acceptance_v1.md','reports/HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01_executor_evidence_v1a.md','reports/HUMAN-GSE196330-FIXED19-AUTHOR-BENCHMARK-01_completion_v2.md','reports/clinical_overview/CLINICAL_RESULTS_REVIEW_20261017_v1/INITIAL_ASSESSMENT.md','results/HUMAN_GSE314596_CLINICAL_REGRESSION_01_v1/README.md','results/HUMAN_PAULI_CLINICAL_01_v1/run01/reports/RESULTS.md']
for s in notes:txt(s)

cohorts=pd.DataFrame([
 ['GSE314596','A−B','cluster6 naive/Tcm-like',16,671,215,539,530,530,32,'same-patient paired edgeR QL; exclude25; log2FC','UMI covariate completed; 530 unchanged'],
 ['GSE246315','A−B','author IL7R-naive',11,792,839,1575,1565,1564,36,'same-patient paired edgeR QL; exclude25; log2FC','A−B depth sensitivity NOT performed'],
 ['GSE253903','AB−reference','C1 mixed memory/Tcm/activation',7,143,467,864,853,853,36,'same-patient paired; fixed853 family','U-reference complete; depth branch ineligible'],
 ['GSE246315','AB−reference','author IL7R-naive',8,1578,636,np.nan,827,827,34,'same-patient paired; fixed853 family','existing branches distinct from A−B'],
 ['GSE314596','AB−reference','cluster6 naive/Tcm-like',16,903,399,np.nan,763,763,34,'same-patient paired; fixed853 family','P16/U11/P16_depth/U11_depth/P_sameU existing branches'],
 ],columns=['cohort','contrast','background','patient_pairs','numerator_cells','comparator_cells','fit_genes','tested_genes','rank_genes','eligible_programs','method','sensitivity'])
save(cohorts,'cohort_estimand_and_denominator_matrix.csv')
themes=pd.DataFrame([
 ['1 低效应/细胞毒梯度','A−B与AB−reference分别重复','A−B EM/cytotoxic两队列BH支持；AB对参考三队列支持','细胞毒A−B深度q.118；CST7外部A−B q.516、6/11患者；共享leading edge','最强主轴，主要与已知记忆—效应连续谱相容','不能命名新细胞类型或把NKT/MAIT当身份'],
 ['2 活化/HLA-II/IFNγ相关降低','主要AB−reference，不能转借A−B','HLA-DRB1三队列log2FC −.854/−.493/−1.402，q.04069/.04140/.000623；IFNγ全集q.01643/.02704/.005029','314596 A−B HLA-DRB1低表达未检验；IFNγ A−B无BH，+UMI q.881；AB U11_depth全集q.170887/主17q.092829','最值得保留的附加关联，但未独立于普通活化/参照组成','假说；不称抗原呈递功能、保护作用或PRDM1机制'],
 ['3 MYC/翻译/RNA量','发现与314596支持，246315未复现','既有leading edge原19为8结构核糖体+8翻译RNA+3其他；鼠Myc扰动参考响应相容','A−B +UMI q.724、外部q.927；AB外部全集q.753；非直接功能测量','降级为背景依赖的生物合成/RNA量关联','不作为确定主线，不称干性、自我更新'],
 ['4 TNF/JAK-STAT/代谢','明显背景依赖','TNF在314596 A−B及深度支持；JAK/STAT/OXPHOS/蛋白酶体在246315 A−B支持','TNF和JAK/STAT跨A−B队列符号相反；OXPHOS相反；蛋白酶体314596覆盖3未评','保留全量反证，不合成普适代谢机制','单队列探索，不作为共同核心'],
 ['5 Tpex/新状态/临床作用','缺乏一致支持','部分蛋白差异与RNA异质性可验证','Tpex A−B异号且无BH；AB在314596负向q.04850；临床BH不支持；外部竞争参照无TPEX优势','当前不能确立','待验证；需要独立表型增量，功能主张还需功能证据'],
],columns=['theme','scope','support','counterevidence','decision','claim_boundary'])
save(themes,'theme_decision_matrix.csv')

common=genes[genes.comparison_status.isin(['SAME_SIGN','OPPOSITE_SIGN'])]
both=common[(common.GSE314596_q_BH_all<.05)&(common.GSE246315_q_BH_all<.05)]
summary={'gene_union_nondefinition':len(genes)-len(defset),'definition_rows':len(defset),'common_tested_symbols':len(common),'same_sign':int((common.comparison_status=='SAME_SIGN').sum()),'opposite_sign':int((common.comparison_status=='OPPOSITE_SIGN').sum()),'significant_both':both.symbol.tolist(),'programs_common_evaluable':int((programs.comparison_status!='NOT_COMPARABLE').sum()),'programs_same_sign':int((programs.comparison_status=='SAME_SIGN').sum()),'programs_opposite_sign':int((programs.comparison_status=='OPPOSITE_SIGN').sum()),'programs_not_comparable':int((programs.comparison_status=='NOT_COMPARABLE').sum())}
write('receipts/DESCRIPTIVE_COUNTS.json',json.dumps(summary,indent=2))

# Standard exportable figures: all available programs and all jointly tested genes.
fig,axs=plt.subplots(1,2,figsize=(14,15),gridspec_kw={'width_ratios':[1,1]})
mat=programs[['GSE314596_NES','GSE314596_depth_NES','GSE246315_NES']].to_numpy()
cmap=plt.get_cmap('RdBu_r').copy();cmap.set_bad('#e5e5e5')
im=axs[0].imshow(np.ma.masked_invalid(mat),cmap=cmap,vmin=-2.3,vmax=2.3,aspect='auto')
axs[0].set_yticks(range(41),programs.pathway,fontsize=8);axs[0].set_xticks(range(3),['314596\nA−B n=16','314596 +UMI\nA−B n=16','246315\nA−B n=11'],fontsize=9)
for i,r in programs.iterrows():
 for j,c in enumerate(['GSE314596','GSE314596_depth','GSE246315']):
  val=r[c+'_NES'];q=r[c+'_q_BH'];axs[0].text(j,i,'NA' if pd.isna(val) else f'{val:.2f}'+('*' if q<.05 else ''),ha='center',va='center',fontsize=7)
axs[0].set_title('Within-candidate contrast: A minus B',fontsize=12)
mat2=op[['GSE253903_NES','GSE246315_NES','GSE314596_NES']].to_numpy()
axs[1].imshow(np.ma.masked_invalid(mat2),cmap=cmap,vmin=-2.3,vmax=2.3,aspect='auto');axs[1].set_yticks([]);axs[1].set_xticks(range(3),['253903\nAB−ref n=7','246315\nAB−ref n=8','314596\nAB−ref n=16'],fontsize=9)
for i,r in op.iterrows():
 for j,c in enumerate(['GSE253903','GSE246315','GSE314596']):
  val=r[c+'_NES'];q=r[c+'_q_all'];axs[1].text(j,i,'NA' if pd.isna(val) else f'{val:.2f}'+('*' if q<.05 else ''),ha='center',va='center',fontsize=7)
axs[1].set_title('Separate contrast: A+B minus reference',fontsize=12)
fig.suptitle('Frozen 41 programs • original NES and BH • no refitting',fontsize=15)
fig.text(.02,.015,'* Original all-evaluable-program BH q<0.05; grey/NA = insufficient coverage.\nPaired patient units; columns have different gene backgrounds. NES magnitudes are not calibrated across contrasts.\nSource CSVs: HUMAN_GSE314596_A_VS_B_RNA_01, HUMAN_CD8_MYC_VALIDATION_01, PUBLICATION_EVIDENCE_REVIEW_20261017. Synthesis v1.',fontsize=9)
fig.tight_layout(rect=[0,.065,1,.97]);fig.savefig(OUT/'figures/all41_two_estimands.png',dpi=170);fig.savefig(OUT/'figures/all41_two_estimands.pdf');plt.close(fig)
fig,ax=plt.subplots(figsize=(8,7));same=common.comparison_status.eq('SAME_SIGN')
ax.scatter(common.loc[~same,'GSE314596_logFC'],common.loc[~same,'GSE246315_logFC'],s=13,c='#b87e5a',alpha=.6,label=f'Opposite sign ({(~same).sum()})')
ax.scatter(common.loc[same,'GSE314596_logFC'],common.loc[same,'GSE246315_logFC'],s=13,c='#317c93',alpha=.6,label=f'Same sign ({same.sum()})')
for symbol in ['S100A10','GZMA','CST7','LDHB','RPS8','NOSIP','HLA-DRA']:
 r=common[common.symbol.eq(symbol)]
 if len(r):ax.annotate(symbol,(r.iloc[0].GSE314596_logFC,r.iloc[0].GSE246315_logFC),xytext={'RPS8':(-18,22),'LDHB':(8,-20),'NOSIP':(-10,12)}.get(symbol,(4,4)),textcoords='offset points',fontsize=9)
ax.axhline(0,color='grey',lw=.7);ax.axvline(0,color='grey',lw=.7);ax.set(xlabel='GSE314596 A−B log2FC (16 paired patients)',ylabel='GSE246315 A−B log2FC (11 paired patients)',title='All 523 jointly tested symbols; no significance filter');ax.legend();fig.text(.06,.015,'Original edgeR QL effects; 530 / 1565 separate BH families. Descriptive, no new association test.\nS100A10 alone has q<0.05 in both. Missing/non-tested genes are in the union CSV. Synthesis v1.',fontsize=9);fig.tight_layout(rect=[0,.06,1,1]);fig.savefig(OUT/'figures/all_joint_gene_effects.png',dpi=180);fig.savefig(OUT/'figures/all_joint_gene_effects.pdf');plt.close(fig)

evidence=[
 ['已验证','A−B RNA','Two independent patient cohorts; 16/11 pairs','EM NES −2.109/−1.910; q .008814/.013672; cytotoxic −1.803/−1.944; q .009034/.007601','跨患者来源重复，但标签和结果同属RNA；EM/细胞毒共享成员','定义之外仍有低效应梯度；不证明新身份',B+'tables/all41_programs.csv'],
 ['已验证','A−B depth','Same GSE314596 16 pairs','EM −1.926 q .020024; cytotoxic −1.555 q .118030; MYC 1.058 q .724160; 0/530 gene q<.05','同一患者、同一数据的条件模型，不是外部重复；UMI包含技术及真实RNA量','最稳健的是EM方向；不能宣称全信号独立于深度',M+'tables/depth_fixed41_programs.csv'],
 ['已验证','AB−reference RNA','Three cohorts 7/8/16 pairs; heterogeneous local reference','GZMA/CST7/CCL4/HLA-DRB1 all three fixed853 q<.05; IFNG response all-set q .016434/.027041/.005029','与A−B是不同估计对象；三队列背景非严格同一；RNA选群共表达依赖保留','低效应及部分免疫活化相关联最重复',P+'fixed19_three_cohort_original_effects.csv'],
 ['已验证','A−B ADT','GSE314596 26 donors; same cells paired RNA/ADT','cluster6 PD1 −.334245 q .039246; CD95 −.375552 q .004223; CD127/CD38 CI include0','正交测量层但不是独立队列；n26不能替RNA n16；门控也不赋身份','较低PD1/CD95相关性；没有Tpex或功能确证','results/HUMAN_GSE314596_ADT_RNA_01_v1/tables/AB_protein_key_contrasts.csv'],
 ['已验证','Other ADT','GSE253902 same Bashore study; 6 patients','PD1-int/CD127-low vs high/low key protein and program CI include0','不是独立研究重复；稀疏门控','未给出完整蛋白复现','results/HUMAN_CD8_ADT_CAI_02_v1/HUMAN-CD8-ADT-CAI-02_evidence_report_v1.md'],
 ['已验证','Trajectory','GSE314596 six k/root combinations','A/B primary medians .032200/.028918; broad overlap','同源RNA图结构；既有结果引用；不是纵向、谱系或A→B证据','不为核心候选增加独立因果支持','results/HUMAN_GSE314596_PAGA_DPT_01_v1/reports/GSE314596_PAGA_DPT_EVIDENCE_REPORT.md'],
 ['已验证','Clinical GSE314596','26 donors; disease EF n21; 24 regressions','48 tests no BH support; disease EF–Tpex rho −.39558 q .607213; all26 q .112940; 24 regressions no rawP<.05','供者级临床是不同证据层，但未建立关联；低精度不等于无关联','无疾病严重度主张支持','reports/clinical_overview/CLINICAL_RESULTS_REVIEW_20261017_v1/INITIAL_ASSESSMENT.md'],
 ['已验证','Clinical Pauli','17 patients; stable7/unstable10; program9','A/B q .274571; six programs q1','独立患者临床端点，A9/B41很稀疏','未建立稳定性关联','results/HUMAN_PAULI_CLINICAL_01_v1/run01/tables/all_8_tests_with_BH.csv'],
 ['已验证','Competing reference','GSE147394 healthy blood, 5 donors; TEM3','query vs TPEX−TCM rho −.341; TPEX−TSCM −.382; TPEX−TEM +.040','独立实验标签，但跨组织参考不能认证动脉身份','未显示TPEX特异优势','reports/HUMAN-GSE253903-GSE147394-NONDEFINITION-COMPETING-COMPARISON-01_executor_evidence_v1a.md'],
 ['已验证','Marchingo perturbation reference','Mouse activated CD8 protein WT vs Myc cKO; mapped to human RNA','162/273 responsive background; human NES1.581 q .000675','跨物种、跨蛋白/RNA层关联，不是人MYC扰动；广泛生物合成响应','不能救回外部未复现MYC主线',M+'reports/RESULTS.md'],
 ['待验证','Fan RNA–TCR bridge','Not completed for A/B','No verified A/B-linked clonality result','交接状态不能当已完成；未查邮箱或下载','不能纳入当前核心证据',P+'REVIEW.md'],
 ['计划','One minimal orthogonal validation','Independent protein-defined naive/Tcm background + paired RNA','Test whether frozen A−B low-effector association retains incremental information within comparable protein phenotype','尚未设计具体阈值、样本量或实施；先确认共同覆盖','若消失则收窄为常见梯度，若保留再讨论附加状态','reports/DECISION.md'],
]
ev=pd.DataFrame(evidence,columns=['evidence_level','module','unit','observations','independence_or_limitation','decision','source']);save(ev,'cross_modal_evidence_map.csv')

literature=[
 ['Cai 2022','10.1038/s41467-022-35281-7','https://www.nature.com/articles/s41467-022-35281-7','HCV抗原特异、纵向血液；PD1/CD127蛋白分群、转录/TCR和IFNγ功能','记忆、细胞毒与耗竭的连续异质性及PD1/CD127表型已被研究；程序命中不赋予动脉Tpex身份','本项目冻结A/B能否在独立普通记忆表型内保留增量？','出版社正文已读；重点Fig2/3与Results；2026-10-17'],
 ['Jin / Maas 2025','10.1186/s13073-025-01541-6','https://link.springer.com/article/10.1186/s13073-025-01541-6','43组织段来自24位男性症状患者；UP32网络、单细胞定位、T细胞Prdm1缺失小鼠','RUNX3/PRDM1及斑块T细胞网络并非新主题；文中Prdm1缺失加速病变，不支持把低效应A直接叫保护性细胞','本项目候选−参照的表达效应能否区别于组织稳定性、组成或已知T细胞状态？','出版社正文已读；Methods sample collection、Results Fig5/6；2026-10-17'],
 ['Mulholland 2025','10.1038/s44161-025-00713-2','https://www.nature.com/articles/s44161-025-00713-2','小鼠动脉PD1-int Slamf6+ Tim3−、IFNγ功能及PD1干预；人血PD1与亚临床冠脉粥样硬化关联','动脉Tpex/PD1与炎症关联已报道；人血关联不是人斑块A/B的功能证明','A/B与蛋白定义记忆或耗竭状态之间究竟什么关系？当前Tpex RNA不一致','首次直接打开工具内部错误；检索返回出版社正文摘要/Main/Discussion及Data availability；未重试下载或声称读完整补充；2026-10-17'],
]
lit=pd.DataFrame(literature,columns=['study','doi','url','original_evidence','already_reported_and_boundary','specific_open_question','verification']);save(lit,'literature_theme_verification.csv')

decision='''# 核心发现决策｜HUMAN-CD8-CORE-EVIDENCE-SYNTHESIS-01

**目前最强核心是：冻结记忆相关CD8候选存在可跨队列重复的低效应转录梯度；A通常比B更低，AB相对各自相近背景也更低。现在主要是已知记忆—效应轴的患者内、跨来源复现，尚无足够证据将其升级为新干细胞样/Tpex细胞或独立MYC机制。** 这是基于全量结果的判断，不是证明“只能是普通记忆”。

已验证的A−B结果：GSE314596 16对A671/B215、GSE246315 11对A792/B839。530/1565全非定义检验基因，共同523个symbol中315同向、208反向；仅S100A10在两队列各自BH均<0.05（log2FC −0.454758/−0.251363，q0.015203/0.041115，患者方向13/16、8/11）。不以显著交集作唯一筛选。EM程序NES −2.109/−1.910、q0.008814/0.013672；细胞毒−1.803/−1.944、q0.009034/0.007601。二者有共享成员，不是两个独立机制。已有深度调整后EM q0.020024，细胞毒q0.118030；没有基因通过530项BH。

反证必须保留：MYC外部q0.927、深度q0.724；TNF/NFκB A−B在两队列NES −1.887/+1.269（q0.009034/0.297323）；Tpex −1.426/+1.297（q0.174392/0.324123）；氧化磷酸化+0.657/−1.772（q0.979929/0.008278）。PASK/TXK只在246315获BH支持，314596低表达未检验，不叫反向。CCL4/CREM在314596显著而246315低表达未检验。NKT/MAIT集合命中不是细胞身份。

AB−相近参考是另一个问题：三队列7/8/16对，对应143/467、1578/636、903/399候选/参照；背景分别C1混合记忆、IL7R-naive和cluster6 naive/Tcm-like，非严格相同。原固定19里GZMA、CST7、CCL4、HLA-DRB1三队列固定853家族均支持降低。除效应轴外，HLA-DRB1/IFNγ响应较低是最值得保留的附加主题，但仍是活化/免疫响应关联：A−B并未重复相同强度，HLA-DRB1在314596 A−B未过表达过滤，IFNγ A−B q0.056/0.230且深度q0.881；AB−参考的IFNγ在U/深度分支亦变弱。不能将它提升为独立抗原呈递功能、保护作用或疾病机制。

蛋白仅提供部分跨层支持：314596 cluster6 A−B PD1 CLR −0.334245、q0.039246；CD95 −0.375552、q0.004223，CD127/CD38区间跨0。该蛋白n26与RNA n16不相同；同一队列另一测量层不算外部队列。现有DPT不提供A→B谱系证据。GSE314596临床26donor与24回归、Pauli17人稳定性均未建立BH支持关联；Fan A/B联动RNA–TCR仍未完成。

**叙事选择：以AB合并作为跨三队列的操作性候选主比较，保留A/B分层作为内部异质性结果。** AB不能被写成均一新细胞群，A/B不能被写成两个新亚型；两种效应各用各的分母、患者数和BH家族。不能将AB的HLA/IFNγ支持移借给A−B，也不能将A−B蛋白差异移借为AB对普通记忆的证实。

**唯一最小下一项验证（计划，未启动）：在独立蛋白定义的相近naive/Tcm背景内，检验冻结A−B低效应关联是否仍有增量。** 需要多位患者的同细胞RNA+蛋白、可靠患者键、可分naive/Tcm/近期活化的蛋白信息（如CD45RA/RO、CCR7并结合活化标志）和足够A/B共同覆盖。先核实这些数据真实可用；现有四蛋白PD1/CD127/CD38/CD95不足以单独解决该竞争背景。沿用冻结A/B及现有非定义端点，不另挑最显著集合，不通过放宽门槛救结果；预先明确患者级效应和不确定区间。若同表型内差异消失，主张收窄为普通状态梯度；若保留，才有理由追问其附加功能。阳性也仍不等于自我更新/分化能力。当前不新开队列、模型、临床、DPT或TCR任务。

已发现：上述冻结结果的方向、大小、覆盖和跨层对应。待检验：独立于普通记忆/活化及深度的增量、生物学功能、干性或Tpex身份、疾病作用。计划仅为上面一项验证建议。
'''
write('reports/DECISION.md',decision)
methods='''# 方法、来源与边界

本任务仅连接、注释、计数与绘制既有输出；不读取RDS/H5AD或原始表达矩阵，不重新拟合、不新评分/GSEA/P/q/相关检验。不连接服务器，不上传非公开数据，不发送消息。环境先用合成外连接及绘图预检；单worker足以处理小表，无安装或共享环境升级。工具rg不可用，改用PowerShell/Python定位；首次PowerShell显示编码异常后使用UTF-8，未改来源文件。

A−B基因采用exact symbol外连接；保留全部530+1565原检验行的并集1572，再补25定义marker共1597行。523为两表共同可检验symbol。不存在的统计保留NA并给原因；LOW_EXPRESSION_NOT_TESTED不是未测得、零效应或方向相反。GSE246315 POLR2J3虽有DE行但原输入symbol非唯一，保留feature ID和标志，按原规则不入1564唯一symbol GSEA；不改名/挑映射。全33538过滤台账分别保留。定义25在两轮主检验排除，其中包含16核心选择marker；这里只给定义标识与覆盖，不恢复它们的检验或当新意。

患者支持直接读取既有每基因正负方向数；GSE246315的model_direction仅按原logFC符号选择已有正/负计数，为算术汇总。患者原logCPM差值全表附上。41程序没有现成逐患者程序一致性检验，明确NOT_ESTIMATED；成员表只能提供已有基因支持，不用leading-edge基因多数票冒充程序患者支持。深度模型没有逐患者条件差值，亦不套用原患者方向为调整后证据。

A−B沿用原edgeR robust QL，GSE314596 539拟合/530BH、GSE246315 1575拟合/1565BH；logFC为log2。原fgseaSimple 1.36.2，seed25390341，10000 permutations，minSize5/maxSize500；固定41中32/36可评，各自有限P的原BH原值保留，不把41当实际BH分母。深度模型保留530基因，只加患者内中心化log2中位UMI；不将其解释为纯技术校正。两个A−B参考背景、检测覆盖和患者数不同；NES不宜按绝对大小直接比作效应倍数。

AB−reference完整853旧冻结基因与41程序另表，保留全集q和主17 q；853是冻结推断家族，外部可评827/763，程序全集36/34/34可评，主17外部实际15可评。旧固定19是发现端选择后的报告集，不是全量创新筛选。已存在的U/深度敏感性另列并附真实分母，不能以A−B的深度结果替代AB分支。当前不重算meta-analysis、同向P、合并FDR或疾病关联。不同对比/统计单位不合并。

证据等级：已验证=已有本地表/报告直接支持，本轮完成来源和派生一致性校验，非底层模型重审或外部独立审计；待验证=尚无对应数据支持的功能/身份/机制或交接；计划=未实施的建议。文献为针对实际主题的原研究核查，不是全面系统综述或新颖性查重证明。三篇DOI、证据层与阅读范围在literature_theme_verification.csv；无未经核实的NKT/MAIT身份推断。检索仅发公共DOI，无患者或非公开数据。

原来源SHA256前后核对见receipts/SOURCE_MANIFEST.csv。原研究对象不打开，完整性不冒称本轮重新hash大型RDS。PROJECT_CURRENT/STATUS未改：本次为只读原证据汇总，交付状态记录在新任务目录。脚本在scripts/human_cd8_core_evidence_synthesis_01.py。输出是本次新派生文件，原文件与冻结标准保留。
'''
write('reports/METHODS_AND_SOURCES.md',methods)

sel=['CD8+.EM','CD8+.cytotoxic','HALLMARK_MYC_TARGETS_V1','HALLMARK_INTERFERON_GAMMA_RESPONSE','HALLMARK_TNFA_SIGNALING_VIA_NFKB','Progenitor.exhausted','Central.memory','HALLMARK_OXIDATIVE_PHOSPHORYLATION','KEGG_JAK_STAT_SIGNALING_PATHWAY','KEGG_PROTEASOME']
brief=programs.set_index('pathway').loc[sel].reset_index()[['pathway']+[c+s for c in ['GSE314596','GSE314596_depth','GSE246315'] for s in ['_NES','_pval','_q_BH','_size','_defined_size']]]
save(brief,'decision_program_values.csv')
gsel=['S100A10','S100A4','GZMA','CST7','CCL4','HLA-DRB1','RGS1','LDHB','RPS8','NOSIP','CREM','PASK','TXK']
gv=genes.set_index('symbol').loc[gsel].reset_index()[['symbol','definition_gene']+[c+s for c in ['GSE314596','GSE246315'] for s in ['_status','_logFC','_PValue','_q_BH_all','_n_patients_model_direction','_n_patients']]+['GSE314596_depth_logFC','GSE314596_depth_q_BH_all']];save(gv,'decision_gene_values.csv')

css='''body{font:16px/1.65 system-ui,"Microsoft YaHei",sans-serif;color:#19313a;background:#f3f6f7;margin:0}main{max-width:1400px;margin:auto;padding:32px}h1{font-size:32px}h2{margin-top:40px;color:#155b70}p{max-width:1050px}a{color:#006d8f}header,.card{background:white;border:1px solid #d6e1e4;border-radius:14px;padding:24px;margin-bottom:20px}.label{font-size:13px;color:#55727a}.scroll{overflow:auto;max-height:650px;background:white;border:1px solid #d8e1e4;margin:16px 0}table{border-collapse:collapse;font-size:13px;white-space:nowrap}th,td{padding:8px 10px;border-bottom:1px solid #e1e7e9;text-align:left}th{background:#e8f0f2;position:sticky;top:0}img{max-width:100%;height:auto}input{padding:10px;width:360px;max-width:90%;font-size:16px}details{margin:14px 0}summary{cursor:pointer;font-weight:bold}.warn{border-left:5px solid #ba6c34;padding-left:16px}.metric{display:inline-block;margin:8px 24px 8px 0;font-size:22px}footer{font-size:13px;color:#617680}'''
body='<header><div class="label">HUMAN-CD8-CORE-EVIDENCE-SYNTHESIS-01 · 2026-10-17 · v1 · 只读证据综合</div><h1>核心目前落在低效应梯度，新增状态仍待证明</h1><p>两队列A−B、三队列AB−相近参考与蛋白/临床证据分开展示。完整保留反向、非显著和不可评结果。</p><div class="metric">523 共同基因</div><div class="metric">315 同向 / 208 反向</div><div class="metric">41 固定程序</div><div class="metric">0 新模型</div></header>'
body+='<nav>'+ ' · '.join(link('#'+i,t) for i,t in [('decision','决策'),('ab','A−B全量'),('ref','AB−参考'),('evidence','跨层证据'),('papers','原研究核查'),('files','完整交付')])+'</nav>'
body+='<section id="decision"><h2>结论与唯一最小下一步</h2>'
for paragraph in decision.split('\n\n')[1:]:body+='<p>'+html.escape(paragraph).replace('**','')+'</p>'
body+='</section><section><h2>每个比较用自己的分母</h2>'+htable(cohorts)+'</section>'
body+='<section id="ab"><h2>A−B：完整背景与深度结果</h2><p>正值=A较高，负值=B较高。314596为75/530、246315为4/1565基因BH显著；41程序共同可评32项，其中22同向、10反向，另外9项不可直接比较。315/523基因同向只是描述性计数，不是显著重复率。基因患者支持来自原logCPM方向；程序患者级一致性未计算，不能从富集P值代替。以下先列关键读数，完整CSV含所有效应、P/q、覆盖、leading edge与缺失原因。</p>'+htable(brief)+htable(gv)
body+='<p class="warn">不是只有双显著结果才有信息：GZMA两队列负向但外部q0.315，患者支持15/16与8/11；CST7外部仅6/11同向、q0.516。S100A10单基因双显著不构成新机制。PASK/TXK与CCL4/CREM的不可评对侧不算方向相反。</p>'
body+='<img src="figures/all_joint_gene_effects.png" alt="全部523共同基因的原A减B log2FC散点图"><details><summary>全部基因可搜索浏览（1597行，含25定义marker）</summary><input id="search" placeholder="输入基因名或状态，例如 LOW_EXPRESSION"><span id="count"></span>'+htable(genes[['symbol','definition_gene','comparison_status','GSE314596_status','GSE314596_logFC','GSE314596_PValue','GSE314596_q_BH_all','GSE314596_n_patients_model_direction','GSE246315_status','GSE246315_logFC','GSE246315_PValue','GSE246315_q_BH_all','GSE246315_n_patients_model_direction','GSE314596_depth_logFC','GSE314596_depth_q_BH_all']]).replace('<table','<table id="genes"',1)+'</details></section>'
body+='<section id="ref"><h2>41程序：两种问题并列但不合并</h2><p>星号为原全集有限P的BH q&lt;0.05；NA为覆盖不足。左侧A−B与右侧AB−reference使用不同基因背景，NES并非可直接比较的统一效应单位。</p><img src="figures/all41_two_estimands.png" alt="所有41程序的两种估计对象及深度结果"><h3>三队列固定19原结果</h3>'+htable(fixed[['gene']+[c+s for c in ['GSE253903','GSE246315','GSE314596'] for s in ['_log2FC','_P','_q853']]])+'<p>完整853全背景另表，19是旧发现端筛出的报告集，不以19代替全量证据。HLA-DRB1与IFNγ关联是候选附加主题，尚未证明超出普通活化背景；TRAC/KLF2在314596反向，MYC外部未支持。已有U及深度敏感性全205行和各分母附后。</p></section>'
body+='<section id="evidence"><h2>少数主题的支持与反证</h2>'+htable(themes)+'<h2>已有蛋白、轨迹、临床各增加了什么</h2>'+htable(ev)+htable(protein)+'</section>'
body+='<section id="papers"><h2>实际主题对应的原研究</h2><p>本次直接核对公共出版社来源；不是借用其功能或疾病结论为项目A/B背书。</p>'
for r in lit.itertuples():body+='<div class="card"><h3>'+link(r.url,r.study+' · '+r.doi)+'</h3><p>'+html.escape(r.original_evidence)+'</p><p>'+html.escape(r.already_reported_and_boundary)+'</p><p>待回答：'+html.escape(r.specific_open_question)+'</p><div class="label">'+html.escape(r.verification)+'</div></div>'
body+='</section><section id="files"><h2>完整交付与可追溯来源</h2><p>'+link('reports/DECISION.md','中文决策')+' · '+link('reports/METHODS_AND_SOURCES.md','方法与边界')+' · '+link('receipts/SOURCE_MANIFEST.csv','来源SHA前后')+' · '+link('receipts/QC.json','核验回执')+'</p><ul>'
for f in sorted((OUT/'tables').glob('*.csv')):body+='<li>'+link('tables/'+f.name,f.name)+'</li>'
body+='</ul><details><summary>实际读取来源（相对路径链接）</summary><ul>'
for s in SOURCES:body+='<li>'+src(s)+'</li>'
body+='</ul></details></section><footer>本轮无新DE/GSEA/临床分析，无原对象修改，无服务器连接、上传或邮件。已验证仅指已有结果及本轮汇总核对；未取得独立身份或功能证据。图件来自同一CSV，Python/pandas/matplotlib版本见环境回执。</footer>'
js='''const q=document.getElementById('search'),rows=[...document.querySelectorAll('#genes tbody tr')];q.addEventListener('input',()=>{let n=0;rows.forEach(r=>{let yes=r.textContent.toLowerCase().includes(q.value.toLowerCase());r.style.display=yes?'':'none';n+=yes});document.getElementById('count').textContent=` ${n} / ${rows.length}`});'''
write('INDEX.html','<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>CD8核心证据综合</title><style>'+css+'</style><main>'+body+'</main><script>'+js+'</script></html>')
write('AUTHORIZATION_AND_LOG.md','''# 授权及执行记录

用户授权HUMAN-CD8-CORE-EVIDENCE-SYNTHESIS-01：只读已有原结果，可在新目录写汇总表/图/报告；禁止重新拟合、改门槛、新扫临床、上传私有数据、邮件。原线程误回旧DPT任务已终止，本任务不重做DPT解读。

开始先检查results，没有本任务同名目录或部分产物；查PROJECT_CURRENT及两个新A−B结果，较新明确授权优先。全量汇总在本地完成，脚本执行环境合成预检通过。无科学模型、RDS/H5AD读取或服务器连接。

技术记录：rg不可用，采用PowerShell和Python；终端初始中文显示异常通过UTF-8修正。Tpex DOI首次直接网页打开内部错误，公共搜索获得同出版社结果；未重新下载或绕过验证。其他两篇出版社正文可读。无被拒动作，无待审批动作，无结果不明的写入。

本次为只读原结果的综合任务，原状态文件与历史行政说明未改。完成状态及SHA/QC均在新目录留存；下一项验证只是建议，未启动。
''')

# Arithmetic / export validation, without recomputing original inference.
checks={}
checks['gene_union_complete']=len(genes)==1597 and genes.symbol.is_unique
checks['original_counts']=len(g)==530 and len(e)==1565 and len(common)==523
checks['definition25_excluded']=len(defset)==25 and not g.symbol.isin(defset).any() and not e.symbol.isin(defset).any()
checks['full41']=len(programs)==41 and len(op)==41
checks['old_full853']=len(ab)==853
checks['patient_direction_sums']=bool(((g.n_patients_positive+g.n_patients_negative+g.n_patients_zero)==16).all() and ((e.n_patients_positive+e.n_patients_negative+e.n_patients_zero)==11).all())
checks['same_opposite_counts']=summary['same_sign']==315 and summary['opposite_sign']==208
checks['no_coercion_of_NA']=int(programs.GSE314596_NES.isna().sum())==9 and int(programs.GSE246315_NES.isna().sum())==5
checks['S100A10_only_joint_significant']=both.symbol.tolist()==['S100A10']
for co,zz in [('GSE314596',g),('GSE246315',e)]:
 back=readback=pd.read_csv(OUT/'tables/A_minus_B_all_genes_union_and_definition.csv').set_index('symbol')
 for col in ['logFC','PValue','q_BH_all']:
  checks[co+'_'+col+'_unchanged']=bool(np.allclose(back.loc[zz.symbol,co+'_'+col],zz[col],rtol=1e-12,atol=0,equal_nan=True))
for s,v in SOURCES.items():v['sha256_after']=sha(ROOT/s);v['unchanged']=v['sha256_before']==v['sha256_after']
checks['all_sources_unchanged']=all(v['unchanged'] for v in SOURCES.values())
pd.DataFrame(SOURCES.values()).to_csv(OUT/'receipts/SOURCE_MANIFEST.csv',index=False,encoding='utf-8-sig')
write('receipts/QC.json',json.dumps({'status':'PASS' if all(checks.values()) else 'FAIL','utc':datetime.now(timezone.utc).isoformat(),'checks':checks,'sources':len(SOURCES),'new_models':0,'raw_objects_opened':False,'server_connected':False,'private_data_uploaded':False,'external_independent_audit':False},indent=2))
assert all(checks.values()),checks
print(json.dumps({'output':str(OUT),'summary':summary,'checks':checks},ensure_ascii=False,indent=2))
