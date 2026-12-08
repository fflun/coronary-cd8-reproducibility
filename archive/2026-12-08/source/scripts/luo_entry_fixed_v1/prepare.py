from pathlib import Path
import sys,json,hashlib,shutil
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01';T=ROOT/'results/tables/LUO_ENTRY_FIXED_v1';P=ROOT/'reports/固定基因空间_CD4CD8入口对照_20261114_v1'
for p in [R,T,P]:p.mkdir(parents=True,exist_ok=True)
assert not (R/'config.json').exists()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
M=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';G=ROOT/'results/tables/LUO_GENE_BOUNDARY_AUDIT_v1'
review=pd.read_csv(ROOT/'results/tables/LUO_MAPPING_FIXED_v1/parent55719_cell_review_decisions.csv.gz',low_memory=False).set_index('barcode')
md=pd.read_csv(M/'fixed_cells.csv').set_index('barcode');remove=pd.read_csv(G/'existing642_rechecked_NO_NEW_EXCLUSION.csv').set_index('barcode');add=pd.read_csv(G/'existing6_rechecked_NO_NEW_ADDITION.csv').set_index('barcode')
auth=ROOT/'results/LUO_CD8_ENTRY_REFIT_v1/run01/authorization.json';oldauth=json.loads(auth.read_text(encoding='utf-8'))
assert len(md)==13330 and len(remove)==642 and len(add)==6
assert set(add.index)==set(oldauth['added']) and set(remove.index)<=set(md.index) and set(add.index).isdisjoint(md.index)
assert remove.previous_642.all() and add.proposed_add_priority.all() and add.dataset.eq('GSE314596').all()
assert set(remove.index)==set(review.index[review.previous_642])
remaining=md.index[~md.index.isin(remove.index)].tolist();expanded=remaining+add.index.tolist();assert len(remaining)==12688 and len(expanded)==12694
u=review.copy();u['BASE']=u.index.isin(md.index);u['MINUS642']=u.index.isin(remaining);u['PLUS6']=u.index.isin(expanded)
u['entry_test_action']=np.select([u.previous_642,u.proposed_add_priority,u.BASE],['TEMPORARY_EXCLUSION_PREVIOUS642','PREVIOUS_APPROVED6_SECONDARY_ADDITION','UNCHANGED_BASE_MEMBER'],default='UNCHANGED_OUTSIDE_TEST')
u['formal_annotation_change']=False
u.to_csv(T/'parent55719_entry_flow.csv.gz',compression='gzip')
flow=u.reset_index().groupby(['dataset','sample_batch','entry_test_action'],dropna=False).agg(parent_cells=('barcode','size'),BASE=('BASE','sum'),MINUS642=('MINUS642','sum'),PLUS6=('PLUS6','sum')).reset_index();flow.to_csv(T/'entry_flow_by_sample.csv',index=False)
u.reset_index().groupby(['H30','entry_test_action'],dropna=False).agg(cells=('barcode','size'),BASE=('BASE','sum'),MINUS642=('MINUS642','sum'),PLUS6=('PLUS6','sum')).reset_index().to_csv(T/'entry_flow_by_old_H30.csv',index=False)
remove.to_csv(T/'excluded642_evidence.csv',encoding='utf-8-sig');add.to_csv(T/'added6_evidence.csv',encoding='utf-8-sig')
pd.DataFrame({'barcode':md.index,'sample_batch':md.sample_batch,'old_cluster':md.old_cluster}).to_csv(R/'baseline_members.csv',index=False)
for arm,ids in [('MINUS642',remaining),('PLUS6',expanded)]:
 z=review.loc[ids,['dataset','sample_batch']].copy();z['old_cluster']=md.old_cluster.reindex(ids).fillna('PRIOR_APPROVED6');z['is_prior6']=z.index.isin(add.index);z.to_csv(R/f'{arm}_members.csv')
add[['dataset','sample_batch']].to_csv(R/'six_metadata.csv')
rr=add[[c for c in add.columns if c.startswith('RNAcounts_')]].rename(columns=lambda c:c.removeprefix('RNAcounts_'));rr.to_csv(R/'six_existing_RNA_counts.csv')
shutil.copy2(M/'selected_features.csv',R/'selected_features.csv');shutil.copy2(M/'h30_pipeline_source.R',R/'h30_pipeline_source.R')
mc=json.loads((M/'config.json').read_text());cfg={k:mc[k] for k in ['seed','panel','fixed_pairs','pair_min_cells','knn','source']}
cfg.update(task='LUO_ENTRY_FIXED_v1',authorization='User authorized fixed mapped gene space and parameters to isolate graded CD4/CD8 entry effects; reuse previously reviewed642 and previously approved6; no new thresholds or formal annotation changes',mapped_run='/home/data/t130627/coronary_Tcell/atlas/results/LUO_MAPPING_FIXED_v1/run01',baseline_sha=json.loads((M/'remote/MAPPED_done.json').read_text())['object_sha'],source_sha='60d7322f4289357ae9cd729232fd343ae1e779016b987d6bf0146c8c662732b6',genes=14275,arms={'BASE':13330,'MINUS642':12688,'PLUS6':12694},resource={'extract_cpu':4,'extract_memory_GiB':96,'fit_workers':2,'cpu_each':4,'memory_GiB_each':32,'total_fit_cpu':8,'total_fit_memory_GiB':64,'UMAP_threads_each':1},interpretation='Entry sensitivity only, same 14275 genes and H30 options. Re-estimate HVG/PCA/Harmony as consequences of membership. Labels are internal references, not truth. No automatic exclusion of remaining uncertain635 or all protein-negative cells.')
dump(R/'config.json',cfg)
inputs=[M/'selected_features.csv',M/'h30_pipeline_source.R',M/'remote/MAPPED_done.json',M/'fixed_cells.csv',G/'existing642_rechecked_NO_NEW_EXCLUSION.csv',G/'existing6_rechecked_NO_NEW_ADDITION.csv',ROOT/'results/tables/LUO_MAPPING_FIXED_v1/parent55719_cell_review_decisions.csv.gz',auth]
dump(R/'input_manifest.json',[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in inputs])
dump(R/'membership_summary.json',{'status':'FROZEN_BEFORE_COMPUTE','BASE':13330,'MINUS642':12688,'PLUS6':12694,'sample_batches':md.sample_batch.nunique(),'excluded642':642,'added6':6,'remaining_635_not_excluded':int(u.loc[remaining,'review_disposition'].eq('HOLD_RNA_UNDETECTED_OTHER_ADT').sum()),'excluded_by_old_H30':remove.H30.value_counts().sort_index().to_dict(),'no_new_scientific_threshold':True})
backup=R/'administrative_before';backup.mkdir()
for n in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copy2(ROOT/n,backup/n)
(P/'固定设计与入口名单.md').write_text('''# 固定14,275基因的CD4/CD8入口对照\n\n2026-11-14；LUO_ENTRY_FIXED_v1/run01。当前用户授权检验已分级入口的影响；既有642暂排和6个获批候选均有原名单与授权记录。\n\n## 三个版本\n\n- BASE：复用上轮MAPPED对象，13,330细胞。\n- MINUS642：只暂排原642个CD4蛋白偏向候选，12,688细胞；并非认定全部642均为确证CD4。\n- PLUS6：在MINUS642上补入此前已获准的6个候选，12,694细胞；这6个不是已确证stem-like。\n\n原14,275基因行及顺序、H30四函数、样本字段、种子20260827和全部参数固定；HVG仍按同一2000/vst规则重选，PCA/Harmony/图和UMAP重新计算。固定基因空间不等于强制固定旧HVG名单。其余635个RNA未检出但蛋白未定者不因“不够肯定”被自动排除；其余待定、DP、γδ/NK/MAIT也不自动加入。正式名单、对象和注释保留。\n\n## 分开检验删点与重新拟合\n\n在BASE旧坐标中只隐藏642得到BASE_CROP，仅作对照，不冒充重跑；与MINUS642在相同12,688成员上比较PCA/Harmony的样本内k20跨界、轮廓、近邻和marker。PLUS6与MINUS642也在共同12,688成员上比较，新增6个单独定位，避免样本量和成员不同造成误读。另列BASE全成员与BASE_CROP的删除直接影响。旧C1/C3、C2/C5、C7/C9只是内部参照，均按条码追踪。\n\n相同细胞与基因的counts和LogNormalize应保持一致；主要验证身份组成、HVG/邻域/分区与marker样本支持。样本内每侧至少10细胞，k20等类别加权；不把sample_batch直接当独立供体，不据细胞级P值认证疾病效应。\n\n## 环境与资源\n\n先在实际环境以合成计数验证减员/补入、完整H30和导出，复用已有成功包及环境；通过后只读MAPPED缓存和主来源slim一次，核新增6个条码/样本及既有RNA面板。输入提取4CPU/96GiB；两个新拟合独立并行，各4CPU/32GiB，合计8CPU/64GiB，UMAP各1线程；BASE不重复。连接仅唯一执行者，遵守一次失败等60秒后仅重试一次。输入身份或计数冲突即停止，不自行换细胞或阈值。\n\n本轮是明确入口敏感性适配，不是罗作者完整人源原数据复现。结论可能是入口影响有限，不以图出现更多空隙为成功标准。\n''',encoding='utf-8')
print((R/'membership_summary.json').read_text())
