"""Freeze reviewed mapping candidates and unchanged cells before computation."""
from pathlib import Path
import sys,json,hashlib,shutil,datetime
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
R=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';T=ROOT/'results/tables/LUO_MAPPING_FIXED_v1';P=ROOT/'reports/基因映射审定与固定细胞对照_20261114_v1'
for p in [R,T,P]:p.mkdir(parents=True,exist_ok=True)
assert not (R/'config.json').exists(),'No duplicate preparation'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
G=ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1';E=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01/collected_final'
x=pd.read_csv(G/'all_source_gene_ID_audit.csv.gz').fillna('');candidate=pd.read_csv(G/'potential_recovered_main_source_rows_NOT_APPLIED.csv')
common=pd.read_csv(E/'common_genes.csv').gene.tolist();fullgenes=pd.read_csv(E/'gene_retention.csv').gene.tolist()
assert len(common)==13777 and len(candidate)==498 and set(candidate.source_symbol).isdisjoint(common)
# Reconstruct one-to-one mapping across all sources. Never collapse multiple rows.
valid=x[x.one_to_one_candidate].copy();assert not valid.duplicated(['dataset','chosen_HGNC_ID']).any()
sets={k:set(z.chosen_HGNC_ID) for k,z in valid.groupby('dataset')};both=set.intersection(*sets.values())
main=x[x.dataset.eq('GSE314596')].set_index('source_symbol').loc[fullgenes].reset_index()
review=main[main.one_to_one_candidate&main.chosen_HGNC_ID.isin(both)&~main.source_symbol.isin(common)]
assert set(review.source_symbol)==set(candidate.source_symbol) and len(review)==498
review=review.merge(candidate[['source_symbol','total_UMI','detected_cells']],on='source_symbol',validate='one_to_one')
assert review.total_UMI.sum()==1162172
review['decision']='APPLY_TO_INDEPENDENT_FEATURE_SELECTION_ONLY'
review['identity_limit']='Three sources lack original IDs; HGNC one-to-one name-supported adaptation, not author alignment-ID certification'
review.to_csv(T/'adjudicated_498_mapping_candidates.csv',index=False,encoding='utf-8-sig')
# Keep original common rows, including unresolved names. Mapping changes additions only.
selected=common+[q for q in fullgenes if q in set(review.source_symbol)]
assert len(selected)==14275 and len(set(selected))==14275
ledger=main.copy();ledger['analysis_feature_key']=ledger.source_symbol
ledger['decision']=np.select([ledger.source_symbol.isin(common),ledger.source_symbol.isin(review.source_symbol)],['KEEP_OLD_COMMON_UNCHANGED','RESTORE_ONE_TO_ONE_CANDIDATE'],default='NOT_ADDED_IN_THIS_TEST')
ledger['retain_original_name_as_stable_computational_key']=True
ledger.to_csv(T/'main_source_feature_decisions.csv.gz',index=False,compression='gzip')
conf=x[(x.candidate_count>1)|(x.within_source_same_ID_rows>1)|x.issues.ne('')].copy()
conf['decision']=np.where(conf.one_to_one_candidate,'ID_RESOLVED_CANDIDATE_ONLY','HOLD_NO_AUTORENAME_OR_COLLAPSE')
conf.to_csv(T/'all_source_conflict_decisions.csv',index=False,encoding='utf-8-sig')
pd.DataFrame({'gene':selected,'order':range(1,len(selected)+1)}).to_csv(R/'selected_features.csv',index=False)
pd.DataFrame({'gene':common}).to_csv(R/'original_common.csv',index=False)

c=pd.read_csv(G/'all55719_RNA_ADT_boundary_evidence.csv.gz',low_memory=False)
oldkeep=c.old_entry.eq('KEEP');fixed=pd.read_csv(E/'fixed_cell_context.csv.gz')
assert len(fixed)==13330 and set(fixed.barcode)==set(c.loc[oldkeep&c.dataset.eq('GSE314596'),'barcode'])
c['in_fixed_test']=c.barcode.isin(fixed.barcode)
c['RNA_codetected']=c.RNA_CD4_hits.gt(0)&c.RNA_CD8_hits.gt(0)
c['existing_gamma_signal']=c.RNA_gammadelta_hits.ge(2)
c['review_disposition']=np.select([
 c.previous_642,c.proposed_add_priority,c.RNA_codetected,
 c.existing_gamma_signal&(oldkeep|c.relative_CD8_protein_review),
 oldkeep&c.RNA_CD8_hits.eq(0)&c.relative_CD8_protein_review,
 oldkeep&c.RNA_CD8_hits.eq(0)&~c.has_ADT,
 oldkeep&c.RNA_CD8_hits.eq(0),
 ~oldkeep&c.relative_CD8_protein_review,
 oldkeep&c.relative_CD8_protein_review,
 oldkeep],['HOLD_CD4_BIASED_EXISTING642','PRIOR_APPROVED6_NO_CHANGE','HOLD_RNA_CODTECTION_NOT_DP_CERTIFIED',
 'HOLD_GAMMA_BOUNDARY_EXISTING_SIGNAL','CD8_PROTEIN_SUPPORTED_RNA_UNDETECTED','HOLD_RNA_UNDETECTED_NO_ADT',
 'HOLD_RNA_UNDETECTED_OTHER_ADT','HOLD_OUTSIDE_KEEP_PROTEIN_SIGNAL','PRIOR_KEEP_WITH_CD8_PROTEIN_SUPPORT',
 'PRIOR_KEEP_NO_NEW_ADJUDICATION'],default='PRIOR_OUTSIDE_KEEP_UNCHANGED')
c['execution_decision']=np.where(c.in_fixed_test,'KEEP_IN_BOTH_ARMS_FOR_MAPPING_CONTRAST','OUTSIDE_BOTH_ARMS_UNCHANGED')
c['formal_membership_change']=False
c.to_csv(T/'parent55719_cell_review_decisions.csv.gz',index=False,compression='gzip')
pending=c[c.previous_642|(oldkeep&c.RNA_CD8_hits.eq(0))|(~oldkeep&c.relative_CD8_protein_review)|c.RNA_codetected|c.proposed_add_priority]
pending.to_csv(T/'pending_cells_adjudication_evidence.csv.gz',index=False,compression='gzip')
c.groupby(['review_disposition','in_fixed_test'],dropna=False).size().rename('cells').reset_index().to_csv(T/'cell_adjudication_summary.csv',index=False)
c.groupby(['dataset','sample_batch','old_entry','review_disposition','in_fixed_test']).size().rename('cells').reset_index().to_csv(T/'cell_adjudication_by_sample.csv',index=False)
fixed.to_csv(R/'fixed_cells.csv',index=False)
cfg=json.loads((E/'config.json').read_text())
cfg.update(task='LUO_MAPPING_FIXED_v1',authorization='User requested candidate and pending-cell adjudication, followed by fixed-cell mapping-only independent contrast',prior_run='/home/data/t130627/coronary_Tcell/atlas/results/LUO_FEATURE_SPACE_AUDIT_v1/run01',baseline_common_sha=json.loads((E/'COMMON_done.json').read_text())['object_sha'],cells=13330,common_features=13777,mapped_features=14275,added_candidates=498,cell_change=False,rename_matrix_rowkeys=False,normalization='Identical LogNormalize implementation; denominator changes as consequence of restored features',resource={'cpu':4,'memory_GiB':32,'UMAP_threads':1,'workers':1,'reason':'Only one new fit; reuse completed COMMON, avoid duplicate control computation'},interpretation='One-to-one HGNC name/ID-guided restoration, original common features preserved; method adaptation, not complete Luo original reproduction')
dump(R/'config.json',cfg)
shutil.copy2(E/'h30_pipeline_source.R',R/'h30_pipeline_source.R')
inputs=[G/'all_source_gene_ID_audit.csv.gz',G/'potential_recovered_main_source_rows_NOT_APPLIED.csv',G/'all55719_RNA_ADT_boundary_evidence.csv.gz',E/'fixed_cell_context.csv.gz',E/'COMMON_done.json',E/'common_genes.csv',E/'gene_retention.csv']
dump(R/'input_manifest.json',[{'path':p.relative_to(ROOT).as_posix(),'sha256':sha(p),'bytes':p.stat().st_size} for p in inputs])
dump(R/'adjudication.json',{'status':'COMPLETE_BEFORE_FIT','mapped_candidates':498,'common_retained':13777,'total_features':14275,'held_original_common_rows':int((main.source_symbol.isin(common)&~main.one_to_one_candidate).sum()),'conflicts_held':int((~conf.one_to_one_candidate).sum()),'fixed_cells':13330,'parent_reviewed':55719,'pending_review_rows':len(pending),'review_categories':c.review_disposition.value_counts().to_dict(),'new_formal_cell_decisions':0,'gene_renames_in_original_objects':0,'mapping_reference':'Existing frozen HGNC 2026-09-09 snapshot; no upgrade'})
(P/'审定与固定设计.md').write_text('''# 基因映射审定与固定细胞对照\n\n本轮按用户授权执行。对照范围为原图主来源GSE314596的13,330个既有CD8细胞／26个sample_batch，复用已完成的COMMON对照，只计算MAPPED一条新分支。不是五来源全图重整合，也不是作者完整人源复刻。\n\n## 已审定的执行选择\n\n- 498行满足冻结HGNC下五来源一对一映射、源内唯一、无未解ID/名称冲突，纳入独立映射适配版。三个来源缺原始ID，因此这是名称支持的映射候选应用，不是原始比对ID已认证。\n- 原13,777行全部保留，包括暂不能唯一解析的行；不因本次审计删旧行，不合并多对一计数。新空间为14,275行。源矩阵原行名保留作稳定计算索引，标准名和ID另表追溯，避免纯改名引入排序或启发式筛选差异。\n- 细胞审定是证据分级：已有642个CD4偏向、RNA双检出、γδ边界及蛋白缺失/冲突者继续待定；已有6个独立批准候选授权不变。本轮两个实验臂均固定13,330个旧成员，任何审阅标签均不触发增删。\n- 原13777→14275的增加才是唯一输入变化；两臂相同基因和细胞的原始计数必须完全一致。标准化分母和HVG变化是恢复基因的后果，不能宣称仅改了标签文字。\n\n## 固定分析及验收\n\n完全复用已验证H30四个函数及种子20260827：LogNormalize 10000、vst HVG2000、PCA30、sample_batch Harmony(theta2/lambda1/sigma0.1)、k20/SNN、Louvain0.6、UMAP cosine/30邻居/min.dist0.3/500轮。环境及函数来源与COMMON逐项核对。4CPU、32GiB、UMAP单线程；只新增一条拟合，顺序依赖不并行重复加载。\n\n先在实际环境用合成计数验证映射选择、旧行保留、计数与LogNormalize算术、完整H30和导出，再读取已验证FULL_input缓存，不重读大型原始源对象。\n\n沿用旧C1/C3、C2/C5、C7/C9成员作为内部参照而非真值；比较样本内每侧至少10细胞的PCA/Harmony k20等类别加权跨界比例、轮廓系数、邻域重叠、HVG、样本聚合marker。只报告描述性样本支持，不把sample_batch当作已认证独立供体，不用UMAP空隙挑方案。细胞身份未决是结果解释限制。\n\n停止条件：输入/条码/计数冲突或预检失败则停止正式计算；连接失败遵守60秒后仅一次重试规则。正式对象、注释和旧结果不覆盖。\n''',encoding='utf-8')
backup=R/'administrative_before';backup.mkdir()
for n in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copy2(ROOT/n,backup/n)
print(json.dumps(json.loads((R/'adjudication.json').read_text()),ensure_ascii=False,indent=2))
