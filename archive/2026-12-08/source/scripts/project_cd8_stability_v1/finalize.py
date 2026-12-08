from pathlib import Path
import sys,json,hashlib,re,shutil
ROOT=Path(__file__).resolve().parents[2];sys.path.insert(0,str(ROOT/'results/LUO_SINGLE_COHORT_v1/run01/local_site'))
import pandas as pd,numpy as np
from scipy.spatial.distance import cdist
R=ROOT/'results/PROJECT_CD8_STABILITY_v1/run01';N=R/'remote';T=ROOT/'results/tables/PROJECT_CD8_STABILITY_v1';F=ROOT/'results/figures/PROJECT_CD8_STABILITY_v1';P=ROOT/'reports/项目CD8状态稳定性_20261114_v1'
E=ROOT/'results/LUO_ENTRY_FIXED_v1/run01'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def j(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def dump(p,x):p.write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def read(p):return pd.read_csv(p).set_index('barcode')
checks={}
def verify(name,x):
 checks[name]=bool(x)
 assert checks[name],name
for name,manifest,root,key in [('inputs',j(R/'input_manifest.json'),ROOT,'path'),('remote',j(R/'remote_manifest.json')['manifest'],N,'name')]:
 verify(name+'_hashes',all((root/v[key]).stat().st_size==v['bytes'] and sha(root/v[key])==v['sha256'] for v in manifest))
pre=j(N/'preflight.json');verify('synthetic_only_preflight',pre['status']=='PREFLIGHT_PASS' and not pre['real_data_read'])
verify('preflight_bound_code_parameters',all(sha(ROOT/'scripts/project_cd8_stability_v1'/k if k=='pipeline.R' else R/k)==v for k,v in pre['hashes'].items()))
verify('all_five_stages_exit0',all(j(N/f'{a}_exit.json')['exit_code']==0 for a in ['preflight','baseline','H0','H1','H2']))
base=j(N/'baseline_done.json');done={a:j(N/f'{a}_done.json') for a in ['H0','H1','H2']}
verify('all_frozen_signatures',all(v['signature']==base['signature'] and v['source_unchanged'] for v in done.values()) and base['source_unchanged'])
verify('source_counts_match_prior',base['signature']['counts']==j(E/'remote/MINUS642_done.json')['counts_sha'])
verify('source_expression_match_prior',base['signature']['data']==j(E/'remote/MINUS642_done.json')['shared_normalized_sha'])
verify('same_seed_exact_harmony_SNN',done['H0']['harmony_max_abs_from_BASE']==0 and done['H0']['SNN_exact'])
md=read(R/'fixed_cells.csv');ids=md.index
verify('members_unchanged',md.equals(read(E/'MINUS642_members.csv')) and len(md)==12688 and md.sample_batch.nunique()==26)
newp=read(N/'BASE_pca.csv.gz');oldp=read(E/'remote/MINUS642_luo_pca.csv.gz')
verify('PCA_export_matches_source',newp.index.equals(oldp.index) and np.array_equal(newp.to_numpy(),oldp.to_numpy()))
baselab=read(N/'BASE_labels_umap.csv.gz');oldlab=read(E/'remote/MINUS642_umap.csv.gz')
verify('baseline_labels_UMAP_reused',baselab.equals(oldlab[baselab.columns]))
lab={a:read(N/f'{a}_labels_umap.csv.gz').loc[ids,'new_cluster'] for a in ['BASE','H0','H1','H2']};lab.update({a:read(N/f'{a}_labels.csv.gz').loc[ids,'new_cluster'] for a in ['G1','G2']})
verify('same_seed_partition_exact',lab['BASE'].equals(lab['H0']))
aris=pd.read_csv(T/'all_partition_ARI.csv');aricheck=[]
def comb2(x):return x*(x-1)/2
for row in aris.itertuples():
 c=pd.crosstab(lab[row.arm_a],lab[row.arm_b]).to_numpy();n=c.sum();ix=comb2(c).sum();ra=comb2(c.sum(1)).sum();cb=comb2(c.sum(0)).sum();expected=ra*cb/comb2(n);v=(ix-expected)/((ra+cb)/2-expected)
 aricheck.append({'a':row.arm_a,'b':row.arm_b,'direct_ARI':float(v),'error':float(abs(v-row.ARI))})
verify('15_ARI_independent_formula',len(aricheck)==15 and max(x['error'] for x in aricheck)<1e-12)
bd=pd.read_csv(T/'boundary_by_sample.csv');distancechecks=[]
for a in ['BASE','H0','H1','H2','PCA']:
 coord=read(N/('BASE_pca.csv.gz' if a=='PCA' else f'{a}_harmony.csv.gz')).loc[ids]
 for ca,cb in j(R/'config.json')['fixed_pairs']:
  pair=ca+'__'+cb;q=bd[(bd.arm==a)&(bd.pair==pair)].copy();q['n']=q.n_a+q.n_b;row=q.sort_values(['n','sample_batch']).iloc[0]
  ii=md.index[md.sample_batch.eq(row.sample_batch)&md.old_cluster.isin([ca,cb])];x=coord.loc[ii].to_numpy();y=md.loc[ii,'old_cluster'].to_numpy();d=cdist(x,x);np.fill_diagonal(d,np.inf);nn=np.argsort(d,axis=1)[:,:min(20,len(ii)-1)];v=(y[nn]!=y[:,None]).mean(1);actual=float(np.mean([v[y==c].mean() for c in [ca,cb]]))
  distancechecks.append({'arm':a,'pair':pair,'sample_batch':row.sample_batch,'direct_cross':actual,'error':abs(actual-row.cross_fraction)})
verify('15_actual_distance_checks',len(distancechecks)==15 and max(x['error'] for x in distancechecks)<1e-12)
counts=read(N/'fixed_panel_counts.csv.gz').loc[ids];log=read(N/'fixed_panel_log.csv.gz').loc[ids];calc=np.log1p(counts[log.columns].to_numpy()/counts.library_size.to_numpy()[:,None]*10000)
verify('all_exported_normalized_values',np.allclose(calc,log.to_numpy(),rtol=0,atol=1e-12))
prior=read(E/'remote/BASE_panel_counts.csv.gz').loc[ids];verify('prior_panel_counts_equal',np.array_equal(counts[prior.columns].to_numpy(),prior.to_numpy()))
prof=pd.read_csv(T/'fixed_expression_new_clusters_by_sample.csv.gz');agg=[]
for a in lab:
 for gene in ['TCF7','CCR7','GZMB','MKI67']:
  q=prof[(prof.arm==a)&(prof.gene==gene)&(prof.cells>=10)].sort_values(['cells','sample_batch','cluster']).iloc[0];ii=ids[md.sample_batch.eq(q.sample_batch)&lab[a].eq(q.cluster)]
  avg=float(log.loc[ii,gene].mean());raw=int(counts.loc[ii,gene].sum());agg.append({'arm':a,'gene':gene,'sample':q.sample_batch,'cluster':q.cluster,'mean_error':float(abs(avg-q.mean_log_expression)),'raw_equal':bool(raw==q.sum_counts)})
verify('24_marker_aggregation_checks',len(agg)==24 and all(x['raw_equal'] and x['mean_error']<1e-12 for x in agg))
verify('figures_present',len(list(F.glob('*.png')))==4 and len(list(F.glob('*.svg')))==4)
verify('project_rules_unchanged',sha(ROOT/'AGENTS.md')==sha(R/'administrative_before/AGENTS.md'))
verify('remote_complete',j(N/'complete.json')['status']=='COMPLETE')
dump(R/'independent_checks.json',{'ARI':aricheck,'distance':distancechecks,'marker':agg,'normalized_values_checked':int(calc.size),'status':'PASS'})
links=[]
for f in P.glob('*.html'):
 for v in re.findall(r'(?:href|src)="([^"]+)"',f.read_text(encoding='utf-8')):links.append((f.parent/v).resolve())
verify('report_links',all(p.exists() or p==R/'delivery_QA.json' for p in links))
dump(R/'delivery_QA.json',{'status':'PASS','checks':checks,'downloaded_files':49,'ARI_checks':15,'real_distance_checks':15,'marker_aggregate_checks':24,'normalized_values_checked':int(calc.size),'visual_review':'Four figures inspected. Marker NA gray and explicitly described; labels B refer to current BASE only. No appearance-based seed selection.','formal_changes':False,'next_stage_started':False})
header='## 2026-11-14 本项目CD8状态稳定性：complete'
body='''PROJECT_CD8_STABILITY_v1/run01。用户明确罗已提供所有可得材料，开始本项目推进；现有缺失细节记作局限，不再把等待罗资料作为前提。固定MINUS642独立比较入口12,688细胞、14,275基因、2000HVG、表达与PCA30；BASE复用，H0同条件回放、H1/H2仅改Harmony种子，G1/G2固定SNN仅改Louvain种子。正式对象、细胞和注释均保留。

已验证：合成预检及5阶段均exit0，源SHA及各分支counts/data/HVG/PCA/行列完全保全；49远端文件SHA、15项ARI独立公式、15真实样本距离、24 marker聚合及全部导出标准化值核验通过。H0的Harmony/SNN/分区完全一致（ARI1）；H1/H2各10簇（BASE12），ARI0.626/0.608，近邻重叠约73%；G1/G2为12/11簇，ARI0.969/0.926。此有限种子对照中，细分变化更多来自Harmony初始化及下游，而非同条件运行失败；没有证明过校正或紧密唯一原因。样本内重点边界变化小且不普遍改善。

独立状态预览：B5为TCF7/LEF1/CCR7/SELL高的naive/早期记忆候选（829，20个样本各≥10）；核心多数保留但边界变动，不认证Tscm/Tpex。B6混合边界（554）无独立稳定对应，不能整簇并入B5；B9细胞周期程序稳定（196，8样本）；B10 IFN程序（144）仅2样本≥10，B11（54）无样本≥10，不升格为独立类型。B编号是本轮BASE，与旧H30同号不同。具体主状态建议见独立预览，尚未替换正式注释。

已读最新GSE314596既有成果交接：2026-10-17报告已有作者临床表26 sample/匿名Label对应，不再沿用更早“没有患者信息”的说法；本次未重新认证桥表或追加疾病统计，旧冻结A/B功能结果不能直接移给新簇。计划下一阶段按本次状态粒度与既有RNA/蛋白逐细胞对齐形成具体注释方案，不再扩大UMAP扫参。源身份、深度/污染、连续结构及功能性干性仍有待验证。四PNG/SVG、样本marker/分区对应、报告与QA已交付，远端任务结束。

[报告与图](reports/项目CD8状态稳定性_20261114_v1/00_项目状态稳定性.html) · [状态解释与项目主线](reports/项目CD8状态稳定性_20261114_v1/状态解释与后续主线.md) · [核验回执](results/PROJECT_CD8_STABILITY_v1/run01/delivery_QA.json)'''
admin=R/'administrative_completion.json'
if not admin.exists():
 backup=R/'administrative_before_completion';backup.mkdir(exist_ok=True);recs=[]
 for name in ['PROJECT_CURRENT.md','STATUS.md']:
  f=ROOT/name;shutil.copy2(f,backup/name);old=f.read_text(encoding='utf-8-sig')
  if header not in old:f.write_text(header+'\n\n'+body+'\n\n'+old if name=='PROJECT_CURRENT.md' else old.rstrip()+'\n\n'+header+'\n\n'+body+'\n',encoding='utf-8')
  recs.append({'path':name,'before_sha':sha(backup/name),'after_sha':sha(f)})
 dump(admin,{'status':'STAGE_COMPLETE','files':recs,'scientific_inputs_changed':False})
files=[p for d in [P,T,F,ROOT/'scripts/project_cd8_stability_v1'] for p in d.iterdir() if p.is_file()]+[R/n for n in ['assessment.json','config.json','delivery_QA.json','independent_checks.json','input_manifest.json','remote_manifest.json','administrative_completion.json']]
dump(R/'delivery_manifest.json',{'files':[{'path':p.relative_to(ROOT).as_posix(),'sha256':sha(p),'bytes':p.stat().st_size} for p in files],'formal_changes':False})
assert all(p.exists() for p in links)
print(json.dumps({'status':'PASS','checks':len(checks),'normalized_values':int(calc.size),'report':str(P/'00_项目状态稳定性.html')},ensure_ascii=False))
