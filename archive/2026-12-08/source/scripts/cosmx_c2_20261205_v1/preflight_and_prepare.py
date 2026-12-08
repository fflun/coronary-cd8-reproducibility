"""Isolated CosMx C2 correspondence analysis. No updates to original results."""
from pathlib import Path
import os,sys,json,hashlib,shutil,gzip,csv,importlib.util,math,time
os.environ.setdefault('OMP_NUM_THREADS','2')
os.environ.setdefault('OPENBLAS_NUM_THREADS','2')
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/COSMX_C2_LUO_20261205_v1/run01'
TAB=ROOT/'results/tables/COSMX_C2_LUO_20261205_v1'
FIG=ROOT/'results/figures/COSMX_C2_LUO_20261205_v1'
REPORT=ROOT/'reports/空间C2对应群与区域重算_20261205_v1'
for p in [RUN,TAB,FIG,REPORT,RUN/'inputs',RUN/'logs',RUN/'source_snapshot']:p.mkdir(parents=True,exist_ok=True)
sys.stdout.reconfigure(encoding='utf-8')
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):h.update(b)
 return h.hexdigest()
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
def old_module():
 p=ROOT/'scripts/run_cosmx_coronary_spatial_cd8_20261202.py'
 spec=importlib.util.spec_from_file_location('frozen_cosmx',p);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
 return m
def preflight():
 m=old_module()
 genes=['CD3D','CD3E','CD3G','CD8A','CD8B','CD4','MS4A1','CD79A','CD19','CD68','SPP1','TCF7','CCR7','SELL','IL7R','GZMB','PRF1','GNLY','GZMK','CD69','FAS','GZMH','NKG7']
 d=pd.DataFrame(0,index=range(4),columns=genes);d['nCount_RNA']=100
 d.loc[0,['CD3D','CD8A','TCF7']]=1;d.loc[1,['CD3D','CD4']]=1;d.loc[2,['CD3D','CD8B','GZMB']]=1;d.loc[3,['CD8A']]=1
 z=m.annotate_t_and_cd8_states(d)
 assert z.is_Strict_CD8.tolist()==[1,0,1,0]
 assert z.is_Early_Any4_NonCyto.tolist()==[1,0,0,0]
 assert np.array_equal(m.count_neighbors_grid(np.array([0.]),np.array([0.]),np.array([1.,4.]),np.array([0.,0.]),2),[1])
 assert abs(m.fisher_exact_2x2_2sided(1,9,11,3)-0.0027594561852200836)<1e-12
 x=pd.DataFrame({'fov':[1,1],'cell_ID':[1,2],'TCF7':[0,3]});p=RUN/'synthetic_io.csv.gz';x.to_csv(p,index=False);assert pd.read_csv(p).equals(x)
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 f,a=plt.subplots();a.plot([0,1],[0,1]);f.savefig(RUN/'synthetic_plot.png');plt.close(f)
 dump(RUN/'python_preflight.json',{'pass':True,'real_data_read':False,'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'matplotlib':matplotlib.__version__,'source_script_sha256':sha(ROOT/'scripts/run_cosmx_coronary_spatial_cd8_20261202.py'),'checks':['frozen eligibility','raw gzip','neighbor distances','Fisher exact independent known value','plot export']})
 plan={'task':'Existing GSE277441 spatial C2 correspondence and regional reanalysis only','authorization':'2026-12-05 user approved starting spatial reanalysis; no forced relabeling',
 'reference':'Fixed protein-QC C2 2153 / all CD8 15973; Luo human Fig3.11 cluster-level logic',
 'entry_primary':'frozen Strict_CD8 = CD3D/E/G>0 & CD8A/B>0 & CD4==0',
 'qc':'inherited nCount_RNA>=20, mean nCount_RNA per FOV>=35 before cell filtering, nCount_negprobes<=2',
 'primary':'Severe donor ALL measured sections; no region/coordinates input to clustering',
 'source_parameters':'Existing C2 h30_pipeline_source.R: LogNormalize10000,vst2000,Scale max10,PCA30,SNN k20 prune1/15,euclidean Annoy50,Louvain0.6 seed20260827',
 'adaptations':['targeted panel caps HVG count at nonconstant measured biological genes; negative/system control probes excluded','single donor no Harmony and no alignment by anatomical FOV','Seurat5.5.1 existing local vs original project5.6.0','uwot display only; no UMAP tuning or UMAP-based selection'],
 'prespecified_sensitivity':['PC15 same resolution0.6','PC30 resolutions0.3 and1.0','remove four defining markers from upstream features, primary settings','UltraClean entry independent clustering, primary settings'],
 'annotation':'review highest TCF7 detection cluster for CCR7/SELL/CD44 support, low relative effector program and contamination. No fixed 35.7% threshold, no per-cell all-marker gate. Freeze identity decision before regional statistics. If unsupported, label unresolved; do not force a target.',
 'reference_support':'shared frozen 110-gene raw panel, C2 vs rest logFC concordance including and excluding four core markers; descriptive, not classifier probability',
 'regional_comparison':'inherit post-QC fixed-parameter geometry, exact recount previous EarlyAny4 baseline; selected cluster vs remaining Strict CD8, same original regions; patient inference limited to single donor',
 'neighborhood':'same post-QC section3 non-T B and IL7+ stromal partners; all CD8 non-target comparator primary, effectors secondary; 2000 within-FOV centered permutations; seed20261202',
 'resources':{'local_processes':1,'math_threads':2,'memory_budget_GiB':6,'parallelism':'sequential data/identity/regions dependency; no remote sessions'},
 'outputs':'independent version; old objects, labels, tables and plots untouched'}
 assert not (RUN/'plan.json').exists(),'Do not overwrite a frozen initialized run'
 dump(RUN/'plan.json',plan)
 for p in [ROOT/'AGENTS.md',ROOT/'PROJECT_CURRENT.md',ROOT/'scripts/run_cosmx_coronary_spatial_cd8_20261202.py',ROOT/'scripts/verify_cosmx_qc_and_stroma_split_20261202.py',ROOT/'results/LUO_PURE_ENTRY_v1/run01/h30_pipeline_source.R']:
  shutil.copy2(p,RUN/'source_snapshot'/p.name)
 print('Python preflight PASS; plan frozen',flush=True)
def prepare():
 assert json.loads((RUN/'python_preflight.json').read_text())['pass']
 assert json.loads((RUN/'r_preflight.json').read_text())['pass']
 assert not (RUN/'prepared.json').exists(),'Reuse prepared data; do not run again'
 m=old_module();dl=ROOT/'results/CORONARY_COSMX_SPATIAL_CD8_20261202_v1/downloads'
 manifest=[];ledgers=[];panels=[]
 for name in ['Severe_S496626','Moderate_S496624','Mild_S496622']:
  print('Preparing',name,flush=True);d=dl/name
  paths={tag:next(d.glob('*'+tag+'_file.csv.gz')) for tag in ['metadata','fov_positions','exprMat']}
  for k,p in paths.items():manifest.append({'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size})
  meta=pd.read_csv(paths['metadata']);fovs=m.cluster_fovs_into_sections(pd.read_csv(paths['fov_positions']))
  hdr=pd.read_csv(paths['exprMat'],nrows=0).columns.tolist()
  bio=[c for c in hdr if c not in ['fov','cell_ID'] and not c.lower().startswith(('negprb','negative','falsecode','systemcontrol'))]
  panels.append({'sample':name,'total_columns':len(hdr),'biological_genes':len(bio),'excluded_controls':[c for c in hdr if c not in bio+['fov','cell_ID']]})
  frames=[]
  for chunk in pd.read_csv(paths['exprMat'],usecols=['fov','cell_ID']+bio,chunksize=4000):
   candidate=(chunk[['CD3D','CD3E','CD3G','CD8A','CD8B','CD4']].sum(axis=1)>0)
   frames.append(chunk.loc[candidate].copy())
  expr=pd.concat(frames,ignore_index=True);del frames
  # Frozen lineage/geometry columns on full tissue; preserved cell order validated.
  core=pd.read_csv(paths['exprMat'],usecols=[g for g in m.TARGET_GENES if g in hdr])
  assert np.array_equal(core[['fov','cell_ID']],meta[['fov','cell_ID']])
  full=pd.concat([meta,core.drop(columns=['fov','cell_ID'])],axis=1)
  assert not full[['fov','cell_ID']].duplicated().any()
  um=float(np.median(np.sqrt(full['Area.um2']/np.maximum(full['Area'],1.))))
  full['x_um']=full.CenterX_global_px*um;full['y_um']=full.CenterY_global_px*um
  full['x_mm']=full.x_um/1000;full['y_mm']=full.y_um/1000
  full['section_id']=full.fov.map(dict(zip(fovs.FOV,fovs.section_id)))
  full['sample']=name
  full['cell_key']=[f'{name}_f{int(f)}_c{int(c)}' for f,c in zip(full.fov,full.cell_ID)]
  means=full.groupby('fov').nCount_RNA.mean()
  full['pass_qc']=(full.nCount_RNA>=20)&(full.nCount_negprobes<=2)&(full.fov.map(means)>=35)
  full=m.annotate_t_and_cd8_states(full)
  full.to_csv(RUN/'inputs'/f'{name}_full_tissue_context.csv.gz',index=False)
  join=expr.merge(full[['fov','cell_ID','cell_key','pass_qc','is_Strict_CD8','is_UltraClean_CD8','is_Broad_CD8_Clean','nCount_RNA','nFeature_RNA','nCount_negprobes','section_id']],on=['fov','cell_ID'],validate='one_to_one')
  qc=join[join.pass_qc].copy()
  qc[['cell_key']+bio].to_csv(RUN/'inputs'/f'{name}_T_context_counts.csv.gz',index=False)
  # No anatomy is given to the clustering/identity script.
  qc[['cell_key','is_Strict_CD8','is_UltraClean_CD8','is_Broad_CD8_Clean','nCount_RNA','nFeature_RNA','nCount_negprobes']].to_csv(RUN/'inputs'/f'{name}_blind_metadata.csv',index=False)
  assert np.all(qc[bio].to_numpy()>=0)
  delta=qc[bio].sum(axis=1).to_numpy()-qc.nCount_RNA.to_numpy()
  ledgers.append({'sample':name,'all_cells':len(full),'qc_cells':int(full.pass_qc.sum()),'strict_cd8':int(qc.is_Strict_CD8.sum()),'ultraclean_cd8':int(qc.is_UltraClean_CD8.sum()),'broad_cd8':int(qc.is_Broad_CD8_Clean.sum()),'raw_strict':int(full.is_Strict_CD8.sum()),'biological_features':len(bio),'count_total_max_abs_error':float(np.max(np.abs(delta)))})
  del full,core,meta,expr,qc,join
 pd.DataFrame(ledgers).to_csv(TAB/'T01_entry_and_qc_ledger.csv',index=False)
 dump(RUN/'probe_coverage.json',panels)
 for p in [ROOT/'results/LUO_PURE_ENTRY_v1/run01/remote/LUO_CD8AB_panel_counts.csv.gz',ROOT/'results/tables/LUO_DISCOVERY_REFINEMENT_v1/M1_pure_cells_6state_DPT_and_FACS.csv.gz']:
  manifest.append({'path':str(p),'sha256':sha(p),'bytes':p.stat().st_size})
 dump(RUN/'input_manifest.json',manifest)
 dump(RUN/'prepared.json',{'pass':True,'ledger':ledgers,'time':time.time()})
 print(json.dumps(ledgers,ensure_ascii=False),flush=True)
if __name__=='__main__':
 {'preflight':preflight,'prepare':prepare}[sys.argv[1]]()
