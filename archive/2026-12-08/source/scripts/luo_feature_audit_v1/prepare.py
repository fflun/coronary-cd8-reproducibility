from pathlib import Path
import hashlib,json,shutil
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/LUO_FEATURE_SPACE_AUDIT_v1/run01'
assert not (RUN/'config.json').exists()
BASE='/home/data/t130627/coronary_Tcell';A=BASE+'/atlas'
old=json.loads((ROOT/'results/LUO_SINGLE_COHORT_v1/run01/config.json').read_text(encoding='utf-8'))
cfg=dict(task='LUO_FEATURE_SPACE_AUDIT_v1',authorization='2026-11-14 user approved main-source common-gene information audit and sample-level boundary validation; no entry/annotation changes',seed=20260827,source=A+'/objects/GSE314596_slim.rds',baseline=A+'/results/LUO_UPSTREAM_RECOMPUTE_v1/run01/luo_upstream_v1.rds',baseline_sha='691461d12906bd5c969ac31211fe2fcb16543c929bad5cc8a06444ec2d12fa0d',panel=old['panel'],fixed_pairs=[['LUO_V1_C1','LUO_V1_C3'],['LUO_V1_C2','LUO_V1_C5'],['LUO_V1_C7','LUO_V1_C9']],pair_min_cells=10,knn=20,other_feature_inputs={ds:A+'/objects/'+ds+'_slim.rds' for ds in ['GSE131778','GSE198750','GSE317680']},resource=dict(extract_cpu=4,extract_memory_GiB=96,fit_workers=2,fit_cpu_each=4,fit_memory_GiB=[24,32],total_fit_cpu=8,UMAP_threads_each=1),interpretation='FULL versus COMMON includes feature pool and normalization denominator effects; same frozen cells; no gene forcing or UMAP search; old labels are internal references, not ground truth')
cfg['other_feature_inputs']['GSE184073']=BASE+'/revision_v4/objects/GSE184073_CD45plus_clean_singlets.rds'
(RUN/'config.json').write_text(json.dumps(cfg,ensure_ascii=False,indent=2),encoding='utf-8')
shutil.copy2(ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/pipeline.R',RUN/'h30_pipeline_source.R')
shutil.copy2(ROOT/'results/LUO_UPSTREAM_RECOMPUTE_v1/run01/remote/cell_comparison.csv',RUN/'context.csv')
manifest=[dict(path=str(p.relative_to(ROOT)),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),bytes=p.stat().st_size) for p in [RUN/'config.json',RUN/'context.csv',RUN/'h30_pipeline_source.R',Path(__file__).with_name('pipeline.R'),Path(__file__).with_name('worker.py')]]
(RUN/'input_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
print('Design frozen; no real counts read.')
