"""Local evidence-only entry preview. No object subset, annotation, or model fitting."""
from pathlib import Path
import json,hashlib,sys,platform,html
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/LUO_CD8_ENTRY_PREVIEW_v1/run01'
TAB=ROOT/'results/tables/LUO_CD8_ENTRY_PREVIEW_v1'
REP=ROOT/'reports/CD8入口逐细胞方案_20261107_v1'
assert not RUN.exists(),'Do not overwrite an existing preview'
for p in [RUN,TAB,REP]:p.mkdir(parents=True,exist_ok=True)
# Actual local environment and synthetic joins/decision precedence before real inputs.
syn=pd.DataFrame({'barcode':['a','b','c'],'old':['KEEP','HOLD','DROP']}).set_index('barcode')
joined=syn.join(pd.DataFrame({'barcode':['b','a'],'protein':[True,False]}).set_index('barcode'))
assert joined.index.equals(syn.index) and pd.isna(joined.loc['c','protein'])
trial=np.select([joined.old.eq('KEEP'),joined.old.eq('HOLD')&joined.protein.eq(True)],['BASE','REVIEW'],default='PENDING')
assert list(trial)==['BASE','REVIEW','PENDING']
(RUN/'preflight.json').write_text(json.dumps({'status':'PASS','scope':'local table joins and preview only','python':platform.python_version(),'pandas':pd.__version__,'numpy':np.__version__,'new_scientific_fit':False},indent=2))
D=ROOT/'results/LUO_TNK_PARENT_v1/run01/collected_final'
files={'crosswalk':D/'diagnostics/cell_crosswalk.csv.gz','RNA':D/'context_raw_panel.csv.gz','ADT':D/'ADT_cells.csv.gz','old_gate':ROOT/'results/tables/atlas_CD8_gate01_cell_decisions.csv','refs':ROOT/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/ADT_sample_reference_quantiles.csv','old54':ROOT/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/all_HOLD_relative_ADT_review_NOT_recovered.csv.gz','old3':ROOT/'results/tables/LUO_MEMORY_ENTRY_AUDIT_v1/priority_review_NOT_recovered_cells.csv','old642':ROOT/'results/tables/LUO_CD4_BOUNDARY_v1/candidate642.csv','formal_entry':ROOT/'results/tables/atlas_CD8_entry_reviewed_v1.csv'}
hashes={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in files.items()}
x=pd.read_csv(files['crosswalk']).set_index('barcode',verify_integrity=True)
rna=pd.read_csv(files['RNA']).set_index('barcode',verify_integrity=True).loc[x.index]
gate=pd.read_csv(files['old_gate']).set_index('barcode',verify_integrity=True)
adt=pd.read_csv(files['ADT']).set_index('barcode',verify_integrity=True)
refs=pd.read_csv(files['refs']).set_index('sample_batch',verify_integrity=True)
assert len(x)==55719 and len(gate)==49783 and len(adt)==45820 and gate.index.isin(x.index).all()
fields=['T_lineage_hits','CD8_hits','CD4_hits','naive_memory_hits','cytotoxic_hits','gammadelta_hits','MAIT_like_hits','myeloid_contamination_hits','candidate_exclude','high_nFeature_flag','low_complexity_flag','support_markers','conflict_markers']
x=x.join(gate[fields]);x=x.join(adt[[c for c in adt if c.startswith('CLR_')]+['author_cell_type','ADT_UMI']])
for field,genes in [('T_lineage_hits',['CD3D','CD3E','TRAC']),('CD8_hits',['CD8A','CD8B']),('CD4_hits',['CD4']),('gammadelta_hits',['TRDC','TRGC1','TRGC2'])]:
 hits=rna[genes].gt(0).sum(axis=1)
 assert np.array_equal(hits.loc[gate.index],x.loc[gate.index,field].astype(int)),field
 x['context_'+field]=hits
# Full legacy myeloid/MAIT panels unavailable for new NK; never fill missing hits with zero.
x['full_legacy_panel_available']=x.index.isin(gate.index)
ref=refs.reindex(x.sample_batch).set_axis(x.index)
valid=ref.reference_evaluable.eq(True)&ref.reference_direction_ok.eq(True)&x.index.isin(adt.index)
protein=(valid & x['CLR_CD8A.1'].ge(ref['CD8_CD8A.1_q50']) & x['CLR_CD4.1'].le(ref['CD8_CD4.1_q75']) & x['CLR_CD3D.1'].ge(ref['CD8_CD3D.1_q25']))
x['ADT_reference_available']=valid;x['relative_CD8_protein_review']=protein
clean=x.CD4_hits.lt(1)&x.gammadelta_hits.lt(2)&x.MAIT_like_hits.lt(2)&x.myeloid_contamination_hits.lt(2)&x.T_lineage_hits.ge(2)&x.candidate_exclude.eq(False)
x['legacy_RNA_no_conflict_T_supported']=clean
# These cluster sets encode prior multi-marker evidence; they are not author cluster IDs.
hset=[1,2,3,4,7,11,12,13];mset=[0,2,4,5,6,10,13,16,17,18,20]
x['two_arm_compatible_context']=x.human_cluster.isin(hset)&x.mouse_cluster.isin(mset)
old642=pd.read_csv(files['old642']).set_index('barcode');old54=pd.read_csv(files['old54']).set_index('barcode');old3=pd.read_csv(files['old3']).set_index('barcode')
assert len(old642)==642 and x.loc[old642.index].old_entry.eq('KEEP').all()
assert protein.loc[old54.index].all() and len(old54)==54
x['previous_642']=x.index.isin(old642.index);x['previous_focus_54']=x.index.isin(old54.index);x['previous_focus_3']=x.index.isin(old3.index)
add=x.old_entry.eq('HOLD')&protein&clean&x.two_arm_compatible_context&x.author_cell_type.eq('TCells')
x['proposed_add_priority']=add
x['review_category']=np.select([x.previous_642,x.old_entry.eq('KEEP'),add,x.old_entry.eq('OUTSIDE_OLD_T_NK')&protein,x.old_entry.eq('DROP')&protein,x.old_entry.eq('HOLD_MAIT'),protein,x.old_entry.eq('DROP')],['暂排候选_既有642','保留比较基线_旧KEEP','新增优先候选_尚未恢复','待定_NK入口蛋白支持','待定_旧DROP蛋白支持','维持MAIT单列','待定_蛋白支持但条件不全','维持原非主入口'],default='待定_证据不足')
x['reason']=np.select([x.previous_642,x.old_entry.eq('KEEP'),add,~x.full_legacy_panel_available,protein&~clean,~valid],['既有642敏感性名单；不等于确证CD4或已删除','沿用旧KEEP比较；不以本轮未命中严格蛋白条件删除','旧HOLD、T≥2、原竞争门未触发、同样本相对CD8蛋白支持、双分支上下文兼容、作者T大类','新增NK缺完整旧RNA排查panel；不得当作无冲突','有蛋白支持但RNA/原排除/身份边界仍待解','无匹配蛋白或可用参照；未命中不代表阴性'],default='尚未满足组合证据；保留原决定')
x['action']='PREVIEW_ONLY_NO_MEMBERSHIP_CHANGE'
baseline=x.old_entry.eq('KEEP');cleanbase=baseline&~x.previous_642
assert baseline.sum()==16323 and cleanbase.sum()==15681 and not (add&baseline).any()
x.to_csv(TAB/'all55719_cell_review.csv.gz',compression='gzip')
x[add].to_csv(TAB/'proposed_add_PRIORITY_NOT_RECOVERED.csv',encoding='utf-8-sig')
x[x.previous_642].to_csv(TAB/'proposed_remove642_NOT_REMOVED.csv',encoding='utf-8-sig')
for keys,n in [(['dataset','sample_batch','old_entry','review_category'],'sample_flow'),(['human_cluster','mouse_cluster','old_entry','review_category'],'cluster_flow'),(['old_entry','review_category'],'old_new_summary')]:
 x.groupby(keys).size().reset_index(name='n').to_csv(TAB/(n+'.csv'),index=False,encoding='utf-8-sig')
# Proposed sets are individually named manifests; never a replacement formal entry file.
for name,mask in [('A_existing16323',baseline),('B_existing15681',cleanbase),('C_proposed_expansion',cleanbase|add)]:
 z=x.loc[mask,['dataset','sample_batch','old_entry','human_cluster','mouse_cluster','review_category']].copy();z['preview_version']=name;z['approved_for_new_compute']=False;z.to_csv(TAB/(name+'_PREVIEW_ONLY.csv'),encoding='utf-8-sig')
comparison=[]
for name,mask in [('A_existing16323',baseline),('B_existing15681',cleanbase),('C_proposed_expansion',cleanbase|add)]:
 for (src,sam),g in x.groupby(['dataset','sample_batch']):comparison.append({'version':name,'dataset':src,'sample_batch':sam,'n':int(mask.loc[g.index].sum()),'added_vs_A':int((mask&~baseline).loc[g.index].sum()),'removed_vs_A':int((~mask&baseline).loc[g.index].sum())})
pd.DataFrame(comparison).to_csv(TAB/'proposed_versions_by_sample.csv',index=False)
x.loc[old54.index].to_csv(TAB/'previous54_rechecked.csv',encoding='utf-8-sig');x.loc[old3.index].to_csv(TAB/'previous3_rechecked.csv',encoding='utf-8-sig')
assert all(hashlib.sha256(p.read_bytes()).hexdigest()==hashes[k] for k,p in files.items())
receipt={'status':'EVIDENCE_PREVIEW_COMPLETE','date':'2026-11-07','cells':len(x),'old_T_hits_reproduced':len(gate),'protein_reference_batches':len(refs),'protein_review_all':int(protein.sum()),'new_priority':int(add.sum()),'new_priority_samples':int(x[add].sample_batch.nunique()),'proposed_C':int((cleanbase|add).sum()),'categories':x.review_category.value_counts().to_dict(),'old54_scope':'old T clusters 5/12 only, not all HOLD','old54_priority_now':int(add.loc[old54.index].sum()),'old3_priority_now':int(add.loc[old3.index].sum()),'formal_changes':0,'scientific_compute_started':False,'input_hashes':hashes,'inputs_unchanged':True}
(RUN/'receipt.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2),encoding='utf-8')
(RUN/'input_manifest.json').write_text(json.dumps([{'path':str(p.relative_to(ROOT)),'sha256':hashes[k]} for k,p in files.items()],ensure_ascii=False,indent=2),encoding='utf-8')
rules={'kind':'unapproved scientific proposal, evidence preview only','protein_rule':'reuse sample CD8 reference: CD8A>=median, CD4<=q75, CD3D>=q25; each CD4/CD8 reference n>=20 and direction check','RNA_rule':'old HOLD; T_lineage_hits>=2; CD4<1, gamma<2, MAIT<2, myeloid<2; existing candidate_exclude FALSE','context_H':hset,'context_M':mset,'author_label':'TCells, supportive only','TCF7_gate':False,'missing_full_panel_for_NK':'unknown, never zero','base':'existing16323 minus existing642, preserves RNA dropout KEEP','sources':['scripts/luo_memory_entry_audit_v1/audit.py:93-109','scripts/audit/freeze_cd8_entry_reviewed_v1.R:45-63','results/tables/LUO_TNK_PARENT_v1/candidate_cluster_review.csv'],'limits':['strict protein rule has low recall; non-hit is not exclusion','original CD4 RNA rule may cause false negatives; conflicts held not deleted','myeloid panel overlaps NK programs; holds are not doublet calls','old RNA labels contribute to protein references; not independent gold standard','no novel NK or DROP recovery without full evidence','no CD8 fit or UMAP rerun']}
(REP/'候选规则_未批准.json').write_text(json.dumps(rules,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(receipt,ensure_ascii=False))
