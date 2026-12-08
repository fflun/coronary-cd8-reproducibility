from pathlib import Path
import sys,json,hashlib,re,datetime
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np,pandas as pd
from scipy.spatial.distance import cdist
R=ROOT/'results/LUO_MAPPING_FIXED_v1/run01';T=ROOT/'results/tables/LUO_MAPPING_FIXED_v1';P=ROOT/'reports/基因映射审定与固定细胞对照_20261114_v1';F=ROOT/'results/figures/LUO_MAPPING_FIXED_v1';N=R/'remote';E=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01/collected_final'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text(encoding='utf-8'))
def dump(p,v):p.write_text(json.dumps(v,ensure_ascii=False,indent=2),encoding='utf-8')
if '--receipt-only' in sys.argv:
 qa=load(R/'delivery_QA.json');assert qa['status']=='PASS' and (R/'administrative_complete_update.json').exists()
 original=load(R/'delivery_manifest.json');dump(R/'delivery_manifest_before_serialization_fix.json',original)
 changed=[v['path'] for v in original if sha(ROOT/v['path'])!=v['sha256']]
 assert changed==['scripts/luo_mapping_fixed_v1/finalize.py'],changed
 repair={'issue':'Final console JSON serialization rejected a numpy bool after all QA, report files and administrative closeout had already succeeded','error':'TypeError: Object of type bool is not JSON serializable','repair':'Convert check values to builtin bool for console display; verify existing receipts and refresh changed script hash only','scientific_rerun':False,'administrative_rewrite':False,'status':'REPAIRED_VERIFIED'}
 dump(R/'finalization_display_repair.json',repair)
 for v in original:
  q=ROOT/v['path'];v.update(bytes=q.stat().st_size,sha256=sha(q))
 original.append({'path':(R/'finalization_display_repair.json').relative_to(ROOT).as_posix(),'bytes':(R/'finalization_display_repair.json').stat().st_size,'sha256':sha(R/'finalization_display_repair.json')})
 dump(R/'delivery_manifest.json',original)
 assert all(sha(ROOT/v['path'])==v['sha256'] for v in original)
 print(json.dumps({'status':'COMPLETE','delivered_files':len(original),'all_checks':qa['checks'],'no_background_task':True},ensure_ascii=False,indent=2));sys.exit(0)
checks={}
checks['frozen_analysis_inputs_unchanged']=all(sha(ROOT/v['path'])==v['sha256'] for v in load(R/'input_manifest.json'))
checks['prior_formal_entry_and_parent_evidence_unchanged']=all(sha(ROOT/v['path'])==v['sha256'] for v in load(ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01/boundary_input_manifest.json'))
manifest=load(R/'remote_manifest.json')['manifest'];checks['remote_23_files_SHA']=len(manifest)==23 and all(sha(N/v['name'])==v['sha256'] and (N/v['name']).stat().st_size==v['bytes'] for v in manifest)
checks['preflight_passed']=load(N/'preflight.json')['status']=='PREFLIGHT_PASS' and load(N/'preflight_exit.json')['exit_code']==0
checks['compute_completed']=load(N/'MAPPED_done.json')['status']=='FIT_COMPLETE' and load(N/'fit_exit.json')['exit_code']==0 and load(N/'complete.json')['status']=='COMPLETE'
for name,val in load(N/'preflight.json')['hashes'].items():
 path=ROOT/'scripts/luo_mapping_fixed_v1'/name if name=='pipeline.R' else R/name
 checks['frozen_'+name]=sha(path)==val
checks['unchanged_H30_source']=sha(R/'h30_pipeline_source.R')==sha(E/'h30_pipeline_source.R')
checks['mapping_independent_QA']=load(R/'mapping_independent_QA.json')['status']=='PASS'
cells=pd.read_csv(T/'parent55719_cell_review_decisions.csv.gz',low_memory=False);fixed=pd.read_csv(R/'fixed_cells.csv').set_index('barcode')
checks['cells_no_mutations']=len(cells)==55719 and cells.barcode.is_unique and not cells.formal_membership_change.any() and int(cells.in_fixed_test.sum())==13330 and set(cells.loc[cells.in_fixed_test,'barcode'])==set(fixed.index)
checks['flow_totals']=int(pd.read_csv(T/'cell_adjudication_summary.csv').cells.sum())==55719 and len(pd.read_csv(T/'pending_cells_adjudication_evidence.csv.gz',low_memory=False))==3464
checks['gene_set_only_additions']=set(pd.read_csv(R/'selected_features.csv').gene)==set(pd.read_csv(R/'original_common.csv').gene)|set(pd.read_csv(T/'adjudicated_498_mapping_candidates.csv').source_symbol)

# Direct pairwise-distance check of one small real sample per pair and space.
bd=pd.read_csv(T/'boundary_by_sample.csv');brute=[]
for space in ['pca','harmony']:
 arr=pd.read_csv(N/f'MAPPED_luo_{space}.csv.gz').set_index('barcode').loc[fixed.index].to_numpy(float)
 for pair,q in bd[bd.arm.eq('MAPPED')&bd.space.eq(space)&bd.sample_batch.ne('ALL')].groupby('pair'):
  row=q.assign(total=q.n_a+q.n_b).sort_values('total').iloc[0];ca,cb=pair.split('__');mask=fixed.old_cluster.isin([ca,cb])&fixed.sample_batch.eq(row.sample_batch)
  x=arr[mask];y=fixed.loc[mask,'old_cluster'].eq(ca).to_numpy();dist=cdist(x,x,'sqeuclidean');np.fill_diagonal(dist,np.inf);ii=np.argsort(dist,axis=1)[:,:20]
  v=(y[ii]!=y[:,None]).mean(1);value=float((v[y].mean()+v[~y].mean())/2)
  assert abs(value-row.cross_fraction)<1e-12
  brute.append({'space':space,'pair':pair,'sample_batch':row.sample_batch,'cells':len(y),'max_error':abs(value-row.cross_fraction)})
checks['real_sample_knn_bruteforce_6']=len(brute)==6
dump(R/'independent_distance_QA.json',{'status':'PASS','checks':brute})

sel=pd.read_csv(R/'selected_features.csv').gene.tolist();units=pd.read_csv(E/'FULL_units.csv');ag=pd.read_csv(E/'FULL_aggregate.csv.gz').set_index('gene')
panel=pd.read_csv(E/'panel_counts.csv.gz').set_index('barcode').loc[fixed.index];effect=pd.read_csv(T/'paper_and_restored_genes_per_sample.csv.gz');errors=[]
for pair in effect.pair.unique():
 ca,cb=pair.split('__');sample=effect[effect.pair.eq(pair)].sample_batch.iloc[0]
 maska=fixed.old_cluster.eq(ca)&fixed.sample_batch.eq(sample);maskb=fixed.old_cluster.eq(cb)&fixed.sample_batch.eq(sample)
 ua=units.loc[units.old_cluster.eq(ca)&units.sample_batch.eq(sample),'unit'].iloc[0];ub=units.loc[units.old_cluster.eq(cb)&units.sample_batch.eq(sample),'unit'].iloc[0]
 for gene in ['TCF7','CD44','CD8A','GZMK']:
  aa=panel.loc[maska,gene].sum();bb=panel.loc[maskb,gene].sum();assert aa==ag.loc[gene,ua] and bb==ag.loc[gene,ub]
  delta=np.log2(1+aa/ag.loc[sel,ua].sum()*1e6)-np.log2(1+bb/ag.loc[sel,ub].sum()*1e6)
  want=effect.loc[effect.pair.eq(pair)&effect.sample_batch.eq(sample)&effect.gene.eq(gene),'delta_MAPPED'].iloc[0]
  assert abs(delta-want)<1e-12;errors.append(abs(delta-want))
checks['independent_cell_marker_aggregation_12']=len(errors)==12 and max(errors)<1e-12
checks['four_figures_exist']=all((F/(n+e)).stat().st_size>10000 for n in ['01_fixed_cell_UMAP','02_sample_UMAP','03_highdim_sample_boundaries','04_marker_sample_support'] for e in ['.png','.svg'])
# Links to receipts exist before validating the complete document.
dump(R/'delivery_QA.json',{'status':'CHECKING'});dump(R/'delivery_manifest.json',{})
doc=(P/'00_映射审定与固定细胞对照.html').read_text(encoding='utf-8');links=re.findall(r'(?:href|src)="([^"]+)"',doc)
missing=[v for v in links if not v.startswith(('http://','https://','#')) and not (P/v).resolve().exists()]
checks['report_links_valid']=not missing
assert all(bool(v) for v in checks.values()),checks
dump(R/'delivery_QA.json',{'status':'PASS','checks':{k:bool(v) for k,v in checks.items()},'independent_marker_max_error':max(errors),'visual_review':'Four PNG figures inspected; readable axes and legends, fixed label/sample colors, clipped heatmap color limits explicitly disclosed','scientific_mutations_to_old_objects':0,'no_new_cohort':True,'no_pending_job':True})

note='''## 2026-11-14 基因映射审定与固定细胞对照：complete

LUO_MAPPING_FIXED_v1/run01。498行五来源一对一映射候选经2490条源记录复核（996原始ID/1494唯一名称支持），旧13777行全部保留，MAPPED14275。55,719父T/NK证据分级、3,464重点待定清单；正式名单不变，两臂固定GSE314596旧13,330细胞/26 sample_batch，含原642身份待定者。原COMMON复用，只新增一条同H30/种子/环境拟合。

合成完整链及正式拟合exit0，23下载文件SHA、共有计数逐项一致、旧输入/结果SHA保全；6个真实样本距离暴力核对、12项独立逐细胞marker聚合通过。两版均11簇，ARI0.708；HVG共享1943/2000，恢复候选56入HVG；PCA/Harmony k20邻域重叠83.93%/73.38%。Harmony样本内跨界配对变化中位：C1/C3 0.000百分点（11/23减少）、C2/C5 +0.024（12/25）、C7/C9 −0.301（10/15）；PCA亦无普遍改善。核心marker方向保留，恢复候选中15/7/25个有描述性样本支持，非多重检验显著性。

结论：映射缺口应修正，但该单因素对照不支持其单独解释整体紧密。身份混合、深度/污染、连续状态等相对贡献尚不能确定；结果仅限主来源固定细胞，非五来源重整合或罗完整人源复刻。4PNG/4SVG、审定清单、流转/marker/高维/参数及QA均交付。正式对象、注释和旧结果保留，无后台任务。建议下一步聚焦父T/NK身份边界，保持基因与方法固定后另做入口对照；该下一步尚未启动。

[报告与图](reports/基因映射审定与固定细胞对照_20261114_v1/00_映射审定与固定细胞对照.html) · [设计与审定](reports/基因映射审定与固定细胞对照_20261114_v1/审定与固定设计.md)

'''
assert not (R/'administrative_complete_update.json').exists(),'No duplicate administrative closeout'
before={n:sha(ROOT/n) for n in ['PROJECT_CURRENT.md','STATUS.md']}
cur=ROOT/'PROJECT_CURRENT.md';cur.write_text(note+cur.read_text(encoding='utf-8'),encoding='utf-8')
with (ROOT/'STATUS.md').open('a',encoding='utf-8') as f:f.write('\n\n'+note)
dump(R/'administrative_complete_update.json',{'before':before,'after':{n:sha(ROOT/n) for n in before},'scientific_input_changes':False,'initial_administrative_snapshot':'administrative_before/'})
paths=[q for folder in [T,P,F,ROOT/'scripts/luo_mapping_fixed_v1'] for q in folder.iterdir() if q.is_file()]+[R/'delivery_QA.json',R/'assessment.json',R/'config.json',R/'adjudication.json',R/'mapping_independent_QA.json',R/'independent_distance_QA.json']
out=[{'path':q.relative_to(ROOT).as_posix(),'bytes':q.stat().st_size,'sha256':sha(q)} for q in paths];dump(R/'delivery_manifest.json',out)
assert all(sha(ROOT/v['path'])==v['sha256'] for v in out)
print(json.dumps({'status':'COMPLETE','delivered_files':len(out),'all_checks':{k:bool(v) for k,v in checks.items()},'no_background_task':True},ensure_ascii=False,indent=2))
