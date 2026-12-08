from pathlib import Path
import json,shutil,pandas as pd
ROOT=Path(__file__).resolve().parents[2];BASE=ROOT/'results/LUO_GSE155512_CD8_v1';BASE.mkdir(exist_ok=False)
old=ROOT/'results/LUO_GSE155512_TNK_v1/run01'
review=pd.read_csv(ROOT/'results/tables/LUO_GSE155512_TNK_v1/all727_new_cluster_evidence.csv.gz',dtype={'sample':str}).set_index('barcode')
rules=json.loads((ROOT/'results/LUO_GSE155512_ENTRY_AUDIT_v1/run01/candidate_rules_PROPOSAL.json').read_text())
rules.update(status='EXPLORATORY_ANALYSIS_RULES_FIXED',authorization='2026-11-14 user requested cell-level CD8 entry followed by internal-state analysis',formal_gate=False,changes_to_thresholds=False)
(BASE/'entry_rules.json').write_text(json.dumps(rules,ensure_ascii=False,indent=2),encoding='utf-8')
review['analysis_entry']=review.B_extended_candidate.map({True:'B_expanded',False:'unresolved_not_in_fixed_analysis'})
review.loc[review.A_core_candidate,'analysis_entry']='A_core_and_B_expanded'
review.to_csv(BASE/'all727_flow.csv.gz',compression='gzip')
pd.crosstab([review.new_cluster,review['sample']],review.analysis_entry).to_csv(BASE/'cluster_sample_entry_flow.csv')
for arm,field,n in [('A','A_core_candidate',115),('B','B_extended_candidate',187)]:
 run=BASE/arm;run.mkdir();cells=review.index[review[field]].tolist();assert len(cells)==n
 review.loc[cells].to_csv(run/'fixed_entry.csv.gz',compression='gzip')
 cfg=json.loads((old/'config.json').read_text());cfg.update(task='LUO_GSE155512_CD8_v1',arm=arm,cells=cells,scope=f'{arm} exploratory CD8 entry {n}; unchanged RNA evidence criteria; not author-exact or formal labels',core_offset=0 if arm=='A' else 4)
 cfg['resources']={'per_branch_CPU':4,'per_branch_GiB':24,'concurrent_branches':2,'total_CPU':8,'total_GiB':48,'UMAP_threads':1}
 (run/'config.json').write_text(json.dumps(cfg,indent=2))
 for name in ['author_GSE155512.R','evidence_methods.R']:shutil.copy2(old/name,run/name)
 source=(old/'pipeline.R').read_text()
 source=source.replace("results/LUO_GSE155512_AUTHOR_v1/run01/author_alldata.rds","results/LUO_GSE155512_TNK_v1/run01/TNK727.rds").replace("ncol(parent)==8867","ncol(parent)==727").replace("ncol(o)==727,'727_fixed_cells'",f"ncol(o)=={n},'fixed_CD8_cells'").replace("'TNK727.rds'","'CD8.rds'")
 source=source.replace("rep(c('004','005','006'),100)","rep(c('005','006'),150)" if arm=='A' else "rep(c('004','005','006'),100)").replace('colnames(o)[1:240]',f'colnames(o)[1:{n}]')
 (run/'pipeline.R').write_text(source,encoding='utf-8')
 worker=(old/'worker.py').read_text().replace('sorted(os.sched_getaffinity(0))[:4]',"sorted(os.sched_getaffinity(0))[CONFIG['core_offset']:CONFIG['core_offset']+4]")
 (run/'worker.py').write_text(worker)
 control=(ROOT/'scripts/luo_gse155512_tnk_v1/control.py').read_text().replace("ROOT/'results/LUO_GSE155512_TNK_v1/run01'",f"ROOT/'results/LUO_GSE155512_CD8_v1/{arm}'").replace("BASE+'/results/LUO_GSE155512_TNK_v1/run01'",f"BASE+'/results/LUO_GSE155512_CD8_v1/{arm}'").replace('transport.RUN = RUN','transport.RUN = RUN.parent').replace('available>30*1024**3','available>55*1024**3').replace('os.cpu_count()-4','os.cpu_count()-8').replace('then 727-cell fit',f'then {n}-cell CD8 fit')
 Path(__file__).with_name(f'control_{arm}.py').write_text(control)
print(review.groupby(['new_cluster','analysis_entry']).size())
