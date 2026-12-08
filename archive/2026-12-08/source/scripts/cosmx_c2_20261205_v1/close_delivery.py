"""Package this independent result, verify frozen input hashes, record administration."""
from preflight_and_prepare import ROOT,RUN,TAB,FIG,REPORT,sha,dump
import json,html,shutil,sys,re
import pandas as pd
from pathlib import Path

assert json.loads((RUN/'independent_statistics_QA.json').read_text())['pass']
assert json.loads((RUN/'regional_complete.json').read_text())['pass']
assert json.loads((RUN/'identity_decision.json').read_text())['confirmed_C2_clusters']==[]
checks=[]
for x in json.loads((RUN/'input_manifest.json').read_text(encoding='utf-8')):
 actual=sha(x['path']);checks.append({'path':x['path'],'unchanged':actual==x['sha256'],'sha256':actual})
assert all(x['unchanged'] for x in checks)
for name,original in [('AGENTS.md',ROOT/'AGENTS.md'),('run_cosmx_coronary_spatial_cd8_20261202.py',ROOT/'scripts/run_cosmx_coronary_spatial_cd8_20261202.py'),('verify_cosmx_qc_and_stroma_split_20261202.py',ROOT/'scripts/verify_cosmx_qc_and_stroma_split_20261202.py'),('h30_pipeline_source.R',ROOT/'results/LUO_PURE_ENTRY_v1/run01/h30_pipeline_source.R')]:
 equal=sha(RUN/'source_snapshot'/name)==sha(original)
 checks.append({'path':str(original),'unchanged':equal,'sha256':sha(original)})
assert all(x['unchanged'] for x in checks)
cl=pd.read_csv(TAB/'T12_strict_cell_identity_region_crosswalk.csv')
assert len(cl)==369 and cl.cell_key.nunique()==369
roles={0:'mixed_candidate_requiring_validation',1:'stromal_signal_rich_unresolved',2:'low_depth_unresolved'}
cl['review_role']=cl.cluster.map(roles)
cl['identity_status']='UNRESOLVED_C2_CORRESPONDENCE'
cl['formal_annotation_changed']=False
cl.to_csv(TAB/'T21_cell_review_roles_NO_FORMAL_RELABEL.csv',index=False)
assert not cl.review_role.isna().any()
old=pd.read_csv(TAB/'T15_old_early_like_cluster_crosswalk.csv')
assert old[old.scope=='all3_sections_descriptive'].n.sum()==369
assert old[(old.scope=='all3_sections_descriptive')&(old.old_early_like==1)].n.sum()==100
for b in ['primary','PC15','res03','res10','omit4','ultraclean']:
 assert (RUN/f'{b}_cd8.rds').is_file()
 p=pd.read_csv(TAB/f'T03_{b}_cell_clusters.csv')
 assert p.cell_key.nunique()==len(p)
 assert set(p.cell_key).issubset(cl.cell_key)

page='''<!doctype html><html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>空间 C2 对应群重算</title><style>body{font-family:system-ui,"Microsoft YaHei",sans-serif;max-width:1200px;margin:36px auto;padding:0 24px;color:#263747;background:#fafbfd;line-height:1.8}h1{font-size:28px}img{width:100%;background:white;border:1px solid #dde3e9;border-radius:8px;margin:18px 0}a{color:#286585}.key{background:#eaf1f6;padding:20px;border-left:4px solid #346e93}small{color:#687781}</style><h1>按 C2 逻辑重算空间数据</h1><small>2026-12-05 · 独立版本 · 既有数据重分析</small><p class="key"><strong>旧空间差异仍在，当前还不能把它直接归给 C2。</strong><br>从完整严格 CD8 入口重新聚类，识别到有相关 marker 的混合候选；尚未确认稳定对应群。没有强行替换正式注释。</p><p><a href="重算结果与解释.md">完整结果、方法适配与边界</a> · <a href="../../results/tables/COSMX_C2_LUO_20261205_v1/T21_cell_review_roles_NO_FORMAL_RELABEL.csv">逐细胞对应表</a> · <a href="../../results/COSMX_C2_LUO_20261205_v1/run01/delivery_QA.json">交付核验回执</a></p><h2>1. 细胞身份对照</h2><img src="../../results/figures/COSMX_C2_LUO_20261205_v1/Fig01_C2_identity_correspondence.png" alt="C2身份与空间新簇对照"><h2>2. 原定义与新候选的区域、邻域对照</h2><img src="../../results/figures/COSMX_C2_LUO_20261205_v1/Fig02_spatial_definition_comparison.png" alt="区域比例和邻域诊断"><p>建议下一步：保留主队列完整 C2 为研究主体；空间身份优先进行多供体共定位验证。若继续当前 CosMx，则先核查分割及转录本位置。</p></html>'''
(REPORT/'00_重算结果入口.html').write_text(page,encoding='utf-8')
for s in re.findall(r'(?:href|src)="([^"]+)"',page):
 if s.endswith('delivery_QA.json'):continue
 assert (REPORT/s).exists(),s
qa={'status':'COMPUTATION_COMPLETE_IDENTITY_UNRESOLVED','input_hash_checks':checks,
 'input_hashes_unchanged':all(x['unchanged'] for x in checks),'n_preserved_manifest_and_snapshot_files':len(checks),
 'real_execution':'local R/Python synthetic preflight passed before raw study matrix preparation',
 'branches_completed':6,'primary_cells':369,'reference_C2_cells':2153,
 'old_early_region_counts_exact':True,'independent_R_tests_pass':True,'cell_role_table_unique':True,
 'confirmed_C2_count':'NOT_ESTABLISHED_DO_NOT_INTERPRET_AS_ZERO',
 'old_formal_labels_changed':False,'new_scientific_removal_thresholds_added':False,
 'output_figures':['Fig01_C2_identity_correspondence','Fig02_spatial_definition_comparison'],
 'visual_review':'PNG inspection completed; legend spacing and one font glyph corrected; no source-image edits',
 'technical_repairs':['R Chinese absolute path fixed by project-relative I/O','Matplotlib unsupported log subscript glyph replaced with plain log2'],
 'administrative_update':'PROJECT_CURRENT and STATUS stage entry; snapshots and before/after hashes separately recorded'}
dump(RUN/'delivery_QA.json',qa)
stage='''## 2026-12-05 空间 C2 对应群与区域重算：计算完成，身份尚未确认

已验证：`COSMX_C2_LUO_20261205_v1/run01` 使用本地有效合成预检环境，保持原空间质控与入口，从重度冠脉供体全横断面369个严格CD8入口独立重聚类，完成主版及5个预设对照。冻结参考为蛋白质控后C2=2,153/15,973；身份判读未使用区域标签。新空间簇0=193有TCF7/CCR7/SELL/CD44支持，但效应与混合信号不符合稳定的完整C2对应，未改正式注释。原早期样区域34/71、6/27、18/77精确复算；新簇区域和邻域仅诊断性呈现，不能改名继承为stem-like结果。旧科学输入及代码清单15项哈希保全，所有新图表及对象独立保存。

待验证：当前空间候选的C2身份，分割/检测深度/真实混合各自影响。未确认不等于目标不存在，不推翻冻结主队列C2。计划：优先多供体共定位；若继续当前空间数据先核分割与转录本位置。未启动新队列或颈动脉TCR重分析。

[图件入口](reports/空间C2对应群与区域重算_20261205_v1/00_重算结果入口.html) · [完整结果](reports/空间C2对应群与区域重算_20261205_v1/重算结果与解释.md) · [核验回执](results/COSMX_C2_LUO_20261205_v1/run01/delivery_QA.json)

'''
assert len(checks)==15
admin=[]
for name in ['PROJECT_CURRENT.md','STATUS.md']:
 p=ROOT/name;before=p.read_bytes()
 if stage.splitlines()[0] not in before.decode('utf-8-sig'):
  snap=RUN/'source_snapshot'/(name+'.before_close')
  assert not snap.exists();snap.write_bytes(before)
  old_text=before.decode('utf-8-sig')
  p.write_text(stage+old_text,encoding='utf-8')
  admin.append({'file':name,'before_sha256':sha(snap),'after_sha256':sha(p),'kind':'administrative update only'})
dump(RUN/'administrative_update.json',admin)
manifest=[]
for folder in [Path(__file__).parent,TAB,FIG,REPORT]:
 for p in sorted(folder.rglob('*')):
  if p.is_file() and '__pycache__' not in str(p):manifest.append({'path':str(p.relative_to(ROOT)),'sha256':sha(p),'bytes':p.stat().st_size})
dump(RUN/'delivery_manifest.json',manifest)
print(json.dumps({'qa':qa['status'],'preserved_hashes':len(checks),'delivery_files':len(manifest),'admin_updates':len(admin)},ensure_ascii=False))
