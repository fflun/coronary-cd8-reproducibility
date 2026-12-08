"""Verify descriptive deliverables, preserve sources, record the completed stage."""
from pathlib import Path
import hashlib,json,shutil
import numpy as np
import pandas as pd
import ifn_composition_prep01 as core
W=core.OUT;R=core.ROOT
checks=[]
def ck(name,v):
    checks.append(dict(check=name,pass_value=bool(v)))
    assert v,name
mem=pd.read_csv(W/'tables/IFN224_members_all_comparisons.csv')
wide=pd.read_csv(W/'tables/IFNG200_four_cohort_comparison.csv')
ck('224 members times six comparisons',len(mem)==224*6)
ck('200 gamma rows',len(wide)==200 and wide.gene.is_unique)
ck('missing effect remains NA',mem.loc[~mem.testable,'logFC'].isna().all())
ck('missing LE remains NA',mem.loc[~mem.testable,'leading_edge'].isna().all())
ck('all-four tested 28',int((wide.tested_cohorts_n==4).sum())==28)
ck('all-four negative 11',int(wide.shared4_tested_negative.sum())==11)
ck('four-way LE five',set(wide.loc[wide.LE_cohorts_n==4,'gene'])=={'CD74','GZMA','HLA-A','HLA-DRB1','PSMB9'})
summ=pd.read_csv(W/'tables/EXISTING_IFNG_EVIDENCE.csv')
for _,r in summ.iterrows():
    src=pd.read_csv(R/r.program_source);x=src[src.pathway.str.contains('INTERFERON_GAMMA')].iloc[0]
    ck(r.analysis_id+' exact existing q',np.isclose(r.q_existing_original_family,x[r.q_source_column],rtol=1e-13,atol=0))
    ck(r.analysis_id+' exact existing NES',np.isclose(r.NES,x.NES,rtol=1e-13,atol=0))
ck('246315 non-significant retained',summ.loc[summ.analysis_id=='GSE246315','q_existing_original_family'].iloc[0]>.1)
old=pd.read_csv(R/'results/HUMAN_CD8_IFN_FOLLOWUP_01_v1/tables/sensitivity_all_planned.csv')
new=pd.read_csv(W/'tables/EXISTING_PROTEIN_SIX_SET_RESULTS_UNCHANGED.csv')
pd.testing.assert_frame_equal(old,new,check_exact=False,rtol=1e-13,atol=0);ck('existing protein12 values preserved',True)
cfg=json.loads((W/'inputs/SIX_SET_REVIEW_ONLY.json').read_text(encoding='utf-8'))
ck('no family or execution selected',not cfg['approved'] and cfg['selected_family'] is None and not cfg['new_GSEA_authorized'])
ck('fixed set hash',core.sha(R/cfg['sets_source'])=='fbf40df53d3d6be708a6e1a35c45cdfe6fa7e80fe16162fff5a061b48d46f9ec')
mm=pd.read_csv(W/'tables/STAGE2_existing_formal_cell_covariates.csv')
ck('formal cell keys unique within cohort',not mm.duplicated(['cohort','cell_key']).any())
ck('formal 9710 cells and 39 pairs',len(mm)==9710 and len(mm[['cohort','patient_unit']].drop_duplicates())==39)
dl=pd.read_csv(W/'tables/IFNG_existing_patient_deltas_long.csv')
ck('delta rows correspond to actual measured gamma only',len(dl)==33*7+81*8+38*16+127*8)
ck('no definition metadata in patient identity',not dl.patient_unit.eq('definition25').any())
ck('delta fields are unadjusted',not dl.depth_adjusted.any())
source=pd.read_csv(W/'tables/SOURCE_MANIFEST.csv')
for _,r in source.iterrows():ck('source unchanged: '+r.path,core.sha(R/r.path)==r.sha256_before==r.sha256_after)
ck('R syntax guards PASS',json.loads((W/'receipts/R_GUARD_TEST.json').read_text())['status']=='PASS')
core.csv('VERIFICATION.csv',pd.DataFrame(checks))
receipt=dict(status='PASS',checks=len(checks),source_files_unchanged=len(source),real_DE=0,new_GSEA=0,new_scores=0,new_labels=0,
    visual_QA='PNG inspected: labels, missingness, legend and source/statistical unit legible',
    R_guard_scope='syntax + synthetic guard validation only, not new fgsea environment preflight',
    R_startup_warnings='C.UTF-8 locale warnings for LC_COLLATE/CTYPE/MONETARY/TIME; ASCII guard test exit0; no research object loaded',
    pending='six-set family and future execution approval; state/depth scientific specification remains unselected',blockers='none for authorized descriptive/preparation work')
core.put('receipts/FINAL_VERIFICATION.json',receipt)
for p in [Path(__file__),R/'scripts/ifn_composition_prep01_guard_test.R']:shutil.copyfile(p,W/'code'/p.name)
title='## 当前完成：2026-10-19 IFN贡献成员对照与敏感性准备\n\n'
body='用户“先启动一，同时准备二”范围内，复用四队列最新完整背景853/3447/1159/6064及已存leadingEdge，完成描述性表图；新DE/GSEA/评分/标签/匹配/SSH均0。200γ成员四队列共同可检验28、均负11、共同LE5（CD74/GZMA/HLA-A/HLA-DRB1/PSMB9）；数据选择交集不是独立验证。246315原q0.116206保留，同队列蛋白结果另列。\n\n已验证：六集合覆盖、蛋白既有12计划项、39患者配对9710细胞既有深度字段和旧深度设计。第二项仅准备；四RNA队列新六集合、成熟/深度调整未执行。两批父任务核查文献/代码已合入。草案selected_family=null/approved=false；未来范围待审，不按结果选家族。\n\n'+f'合成接口/R语法防护及{len(checks)}项核对PASS，{len(source)}个实际读取源文件SHA不变，图目视通过。无执行阻断；待验证功能机制、严格同状态可比性及调整后效应。交付：[一页结果](results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1/reports/ONE_PAGE.md)，[第二阶段准备](results/HUMAN_CD8_IFN_COMPOSITION_AND_SENSITIVITY_PREP_01_v1/reports/STAGE2_PREPARATION.md)。\n\n'
p=R/'PROJECT_CURRENT.md';oldstate=p.read_text(encoding='utf-8')
if title not in oldstate:p.write_text(title+body+oldstate,encoding='utf-8')
p=R/'STATUS.md';status=p.read_text(encoding='utf-8')
if title not in status:p.write_text(status+'\n\n'+title+body,encoding='utf-8')
manifest=[dict(path=p.relative_to(W).as_posix(),bytes=p.stat().st_size,sha256=core.sha(p)) for p in sorted(W.rglob('*')) if p.is_file() and p.name!='DELIVERY_MANIFEST.json']
core.put('DELIVERY_MANIFEST.json',manifest)
print(json.dumps(dict(**receipt,deliverable_files=len(manifest)),ensure_ascii=False,indent=2))
