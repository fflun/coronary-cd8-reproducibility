"""Validate delivered entry-only comparison and record completed project stage."""
from pathlib import Path
import sys, json, hashlib, re, datetime, shutil
from urllib.parse import unquote
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
R=ROOT/'results/LUO_ENTRY_FIXED_v1/run01'; N=R/'remote'
T=ROOT/'results/tables/LUO_ENTRY_FIXED_v1'; F=ROOT/'results/figures/LUO_ENTRY_FIXED_v1'
P=ROOT/'reports/固定基因空间_CD4CD8入口对照_20261114_v1'
M=ROOT/'results/LUO_MAPPING_FIXED_v1/run01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def read(p):return pd.read_csv(p).set_index('barcode')
checks={}; details={}
def verify(name,value):
 checks[name]=bool(value)
 if not checks[name]:raise AssertionError(name)

for label,manifest,root,key in [
 ('frozen_inputs',j(R/'input_manifest.json'),ROOT,'path'),
 ('prior_parent_identity_inputs',j(ROOT/'results/LUO_GENE_BOUNDARY_AUDIT_v1/run01/boundary_input_manifest.json'),ROOT,'path'),
 ('remote_downloads',j(R/'remote_manifest.json')['manifest'],N,'name')]:
 verify(label,all((root/x[key]).stat().st_size==x['bytes'] and sha(root/x[key])==x['sha256'] for x in manifest))
 details[label+'_files']=len(manifest)
pre=j(N/'preflight.json')
verify('preflight_synthetic_complete',pre['status']=='PREFLIGHT_PASS' and not pre['real_data_read'])
verify('preflight_scientific_code_and_inputs_bound',all(sha((ROOT/'scripts/luo_entry_fixed_v1'/name) if name=='pipeline.R' else R/name)==h for name,h in pre['hashes'].items()))
verify('all_stages_exit_zero',all(j(N/(name+'_exit.json'))['exit_code']==0 for name in ['preflight','extract','MINUS642','PLUS6']))
verify('remote_complete',j(N/'complete.json')['status']=='COMPLETE')
ex=j(N/'extract_done.json'); done=[j(N/(a+'_done.json')) for a in ['MINUS642','PLUS6']]
verify('gene_space_and_shared_normalization',ex['genes']==14275 and ex['counts_common_exact'] and all(d['genes']==14275 and d['shared_normalized_sha']==ex['normalized_common_sha'] for d in done))
verify('source_and_baseline_receipts',ex['source_before_after']=={'base':j(R/'config.json')['baseline_sha'],'source':j(R/'config.json')['source_sha']})
base=read(R/'baseline_members.csv'); keep=read(R/'MINUS642_members.csv'); plus=read(R/'PLUS6_members.csv')
removed=read(T/'excluded642_evidence.csv'); six=read(T/'added6_evidence.csv')
verify('exact_reviewed_members',len(base)==13330 and len(keep)==12688 and len(plus)==12694 and set(keep.index)==set(base.index)-set(removed.index) and set(plus.index)==set(keep.index)|set(six.index) and set(six.index)==set(j(ROOT/'results/LUO_CD8_ENTRY_REFIT_v1/run01/authorization.json')['added']))
verify('unique_members_and_26_samples',all(z.index.is_unique and z.sample_batch.nunique()==26 for z in [base,keep,plus]))
verify('same_genes_order_and_H30_functions',all(sha(R/n)==sha(M/n) for n in ['selected_features.csv','h30_pipeline_source.R']))
flow=pd.read_csv(T/'entry_flow_by_sample.csv')
verify('parent_flow_conserves_cells',flow.parent_cells.sum()==55719 and flow[['BASE','MINUS642','PLUS6']].sum().tolist()==[13330,12688,12694])
review=pd.read_csv(T/'parent55719_entry_flow.csv.gz',low_memory=False).set_index('barcode')
verify('remaining_uncertain635_unchanged',int(review.loc[keep.index,'review_disposition'].eq('HOLD_RNA_UNDETECTED_OTHER_ADT').sum())==635 and not review.formal_annotation_change.any())
sixcounts=pd.read_csv(N/'six_full_gene_counts.csv.gz').set_index('gene')
original=read(R/'six_existing_RNA_counts.csv')
verify('six_RNA_panel_486_values_match',np.array_equal(sixcounts.loc[original.columns,original.index].to_numpy().T,original.to_numpy()))
verify('six_full_gene_counts_integer',sixcounts.shape==(14275,6) and np.equal(sixcounts.to_numpy(),np.floor(sixcounts.to_numpy())).all())

# Independently verify real sample nearest-neighbor crossing by full distance sort.
bd=pd.read_csv(T/'boundary_by_sample.csv'); cfg=j(R/'config.json'); direct_checks=[]
for space in ['pca','harmony']:
 coords={'BASE_ANCHORS':read(M/f'remote/MAPPED_luo_{space}.csv.gz'),
         'BASE_CROP':read(M/f'remote/MAPPED_luo_{space}.csv.gz'),
         'MINUS642':read(N/f'MINUS642_luo_{space}.csv.gz'),
         'PLUS6_COMMON':read(N/f'PLUS6_luo_{space}.csv.gz')}
 for ca,cb in cfg['fixed_pairs']:
  pair=ca+'__'+cb
  candidates=bd[(bd.space==space)&(bd.pair==pair)&(bd.arm=='BASE_CROP')&(bd.sample_batch!='ALL')]
  sample=candidates.sort_values(['pool_size','sample_batch']).iloc[0].sample_batch
  for arm in coords:
   meta=base if arm=='BASE_ANCHORS' else keep
   ids=meta.index[(meta.sample_batch==sample)&meta.old_cluster.isin([ca,cb])]
   x=coords[arm].loc[ids].to_numpy(float); y=meta.loc[ids,'old_cluster'].to_numpy()
   distances=cdist(x,x); np.fill_diagonal(distances,np.inf)
   k=min(20,len(ids)-1); ii=np.argsort(distances,axis=1)[:,:k]
   cross=(y[ii]!=y[:,None]).mean(axis=1); anchors=ids.isin(keep.index)
   actual=float(np.mean([cross[anchors&(y==c)].mean() for c in [ca,cb]]))
   expected=float(bd[(bd.space==space)&(bd.pair==pair)&(bd.arm==arm)&(bd.sample_batch==sample)].iloc[0].cross_fraction)
   direct_checks.append({'space':space,'pair':pair,'sample_batch':sample,'arm':arm,'full_distance_cross':actual,'reported_cross':expected,'error':abs(actual-expected)})
verify('24_real_boundary_distance_checks',len(direct_checks)==24 and max(x['error'] for x in direct_checks)<1e-12)
paired=pd.read_csv(T/'paired_boundary_changes.csv')
q=paired.pivot(index=['space','pair','sample_batch'],columns='comparison',values='raw_delta_cross')
verify('removal_effect_decomposition',np.allclose(q.DIRECT_POOL_REMOVAL+q.REFIT_AFTER_REMOVAL,q.TOTAL_REMOVAL_EFFECT,rtol=0,atol=1e-12))
verify('paired_same_anchor_counts',(paired.n_a_before==paired.n_a_after).all() and (paired.n_b_before==paired.n_b_after).all())
summary=pd.read_csv(T/'boundary_change_summary.csv')
verify('matched_sample_counts',all(summary.loc[summary.pair==a+'__'+b,'samples'].eq(n).all() for (a,b),n in zip(cfg['fixed_pairs'],[23,25,12])))

# Direct cell-level aggregation with all-gene library sizes, separate from R sums.
panel=read(N/'BASE_panel_counts.csv.gz'); marker=pd.read_csv(T/'paper_marker_by_sample.csv'); marker_checks=[]
for ca,cb in cfg['fixed_pairs']:
 pair=ca+'__'+cb
 sample=bd[(bd.space=='pca')&(bd.pair==pair)&(bd.arm=='BASE_CROP')&(bd.sample_batch!='ALL')].sort_values(['pool_size','sample_batch']).iloc[0].sample_batch
 for arm,meta in [('BASE',base),('MINUS642',keep)]:
  for gene in ['TCF7','CCR7','CD8A','GZMK']:
   val=[]
   for group in [ca,cb]:
    ids=meta.index[(meta.sample_batch==sample)&meta.old_cluster.eq(group)]
    val.append(float(np.log2(1+panel.loc[ids,gene].sum()/panel.loc[ids,'library_size'].sum()*1e6)))
   actual=val[0]-val[1]
   expected=float(marker[(marker.arm==arm)&(marker.pair==pair)&(marker.sample_batch==sample)&(marker.gene==gene)].iloc[0].delta)
   marker_checks.append({'arm':arm,'pair':pair,'sample_batch':sample,'gene':gene,'direct_delta':actual,'reported_delta':expected,'error':abs(actual-expected)})
verify('24_real_marker_aggregation_checks',len(marker_checks)==24 and max(x['error'] for x in marker_checks)<1e-10)
dump(R/'independent_checks.json',{'boundary':direct_checks,'marker':marker_checks,'no_new_fits':True,'status':'PASS'})

verify('four_png_four_svg',len(list(F.glob('*.png')))==4 and len(list(F.glob('*.svg')))==4 and all(p.stat().st_size>1000 for p in F.iterdir()))
details['visual_review']='All four PNG inspected: readable labels, matching old-cluster colors, numerical range disclosure, no clipping; BASE/CROP axes identical; other fits untransformed.'
html=P/'00_固定基因空间入口对照.html'
paths=[(P/unquote(x.split('#')[0])).resolve() for x in re.findall(r'(?:href|src)="([^"]+)"',html.read_text(encoding='utf-8')) if x and not x.startswith(('https:','http:','#'))]
pending={R/'delivery_QA.json',R/'delivery_manifest.json'}
verify('report_local_links',all(p.exists() or p in pending for p in paths))
details['local_link_count']=len(paths)
verify('rules_preserved',sha(ROOT/'AGENTS.md')==sha(R/'administrative_before/AGENTS.md'))
dump(R/'delivery_QA.json',{'status':'PASS','checks':checks,'details':details,'real_boundary_checks':24,'real_marker_checks':24,'six_panel_checks':486,'formal_changes':False,'next_stage_started':False})

header='## 2026-11-14 固定基因空间CD4/CD8入口对照：complete'
stage='''LUO_ENTRY_FIXED_v1/run01。已验证：固定14,275基因行与顺序、H30函数/参数/种子及环境；复用BASE13,330，只重跑MINUS642 12,688和PLUS6 12,694。既有642候选暂排、此前获准6候选补入，其余635未决者保留。两分支合成预检后并行完成，exit0；共同细胞计数及标准化表达一致，来源/基线SHA保全。48个收取文件SHA、24项真实样本距离、24项逐细胞marker独立复核、486项新增6候选既有RNA值通过；4PNG/4SVG及报告本地链接验收通过。

两新版本12/11簇；HVG共有1947/2000（BASE→暂排）及1999/2000（暂排→补6）。共同细胞PCA近邻重叠86.70%/97.94%，Harmony67.98%/71.52%。与同成员旧坐标相比，暂排后重算的Harmony样本内跨界中位变化：C1/C3 −0.069、C2/C5 −0.063、C7/C9 +0.652百分点（23/25/12个sample_batch）；连同移出近邻池的总影响+0.525/+0.069/+1.674百分点，无普遍改善。C7/C9记忆/效应marker方向支持仍保留。补6扰动在Harmony后邻域变化较大、簇数12→11，提示细分不稳定，不能直接断言过校正或算法错误。

尚不能确定：其余身份、深度/污染、连续状态、整合优化的相对贡献；642并非全部确证CD4，6候选非确证stem-like，sample_batch不等于全部独立供体。本轮是主来源入口敏感性适配，非罗完整人源复现或五来源重整合。正式名单、对象、注释和旧结果未改；远端两计算已结束。建议下一步固定PCA输入与细胞名单，单独检查Harmony/图聚类稳定性；仅建议，未启动。

[报告与图](reports/固定基因空间_CD4CD8入口对照_20261114_v1/00_固定基因空间入口对照.html) · [冻结设计](reports/固定基因空间_CD4CD8入口对照_20261114_v1/固定设计与入口名单.md) · [核验回执](results/LUO_ENTRY_FIXED_v1/run01/delivery_QA.json)'''
admin=R/'administrative_completion.json'
if not admin.exists():
 before=R/'administrative_before_completion';before.mkdir(exist_ok=True)
 records=[]
 for name in ['PROJECT_CURRENT.md','STATUS.md']:
  p=ROOT/name;old=p.read_text(encoding='utf-8-sig');shutil.copy2(p,before/name)
  if header not in old:
   new=header+'\n\n'+stage+'\n\n'+old if name=='PROJECT_CURRENT.md' else old.rstrip()+'\n\n'+header+'\n\n'+stage+'\n'
   p.write_text(new,encoding='utf-8')
  records.append({'path':name,'before_sha':sha(before/name),'after_sha':sha(p)})
 dump(admin,{'status':'COMPLETED_STAGE_RECORDED','administrative_changes_only':True,'files':records})
files=list(T.iterdir())+list(F.iterdir())+list(P.iterdir())+list((ROOT/'scripts/luo_entry_fixed_v1').glob('*.py'))+[ROOT/'scripts/luo_entry_fixed_v1/pipeline.R']
files += [R/n for n in ['delivery_QA.json','independent_checks.json','assessment.json','identity_summary.json','roundoff_review.json','input_manifest.json','remote_manifest.json','config.json','administrative_completion.json']]
dump(R/'delivery_manifest.json',{'files':[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in files if p.is_file()],'remote_files':'remote_manifest.json','formal_changes':False})
assert all(p.exists() for p in paths)
print(json.dumps({'status':'PASS','checks':len(checks),'boundary_checks':24,'marker_checks':24,'remote_files':details['remote_downloads_files'],'report':str(html)},ensure_ascii=False))
