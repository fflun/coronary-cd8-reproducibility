"""Authorized Pauli 752-cell clinical analysis; staged, immutable scientific inputs."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):os.environ[key]='1'
import sys,json,csv,hashlib,shutil,math,itertools,bisect,traceback,importlib.util
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'results/HUMAN_PAULI_CLINICAL_01_v1';RUN=BASE/'run01'
sys.path[:0]=[str(ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'),str(ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/private_packages')]
import numpy as np,pandas as pd,scipy,h5py,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy import stats
from threadpoolctl import threadpool_info
ABPATH=ROOT/'scripts/atlas/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01.py'
spec=importlib.util.spec_from_file_location('frozen_ab',ABPATH);AB=importlib.util.module_from_spec(spec);spec.loader.exec_module(AB)
H5=ROOT/'results/HUMAN_GSE247238_GSE294291_PAIRED_CD8_FEASIBILITY_01_v1/sources/unpacked/scRNA_final_dataset/GRCh38-p14-Gencode_v44_with_intron_final_data.h5ad'
LEDGER=ROOT/'results/tables/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_v1_cell_evidence_ledger.csv'
CHECKS=[]
def now():return datetime.now(timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def jread(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def dump(p,x):Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False)+'\n',encoding='utf-8')
def log(event,**kw):
 with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps({'utc':now(),'event':event,**kw},ensure_ascii=False)+'\n')
 print(event,flush=True)
def check(name,ok,detail=''):
 CHECKS.append({'check':name,'pass':bool(ok),'detail':str(detail)})
 if not ok:raise AssertionError(name+': '+str(detail))
def table(name,data):pd.DataFrame(data).to_csv(RUN/'tables'/name,index=False,encoding='utf-8-sig',na_rep='NA',float_format='%.17g')
def config():return jread(RUN/'inputs/config.json')
def num(v):return None if not np.isfinite(v) else float(v)
def bh_fixed(p):
 a=np.array(p,float);good=np.isfinite(a);work=np.where(good,a,1.);order=np.argsort(work,kind='stable');q=np.empty(len(work));q[order]=np.minimum.accumulate((work[order]*len(work)/np.arange(1,len(work)+1))[::-1])[::-1].clip(0,1);q[~good]=np.nan;return q
def independent_p(x,y,method):
 x=list(map(float,x));y=list(map(float,y));n,m=len(x),len(y)
 u=sum((a>b)+.5*(a==b) for a in x for b in y)
 if method=='exact':
  maximum=max(u,n*m-u);hits=total=0
  for comb in itertools.combinations(range(1,n+m+1),n):
   total+=1;hits+=sum(comb)-n*(n+1)/2>=maximum
  return u,min(1.,2*hits/total)
 counts={v:(x+y).count(v) for v in set(x+y)};N=n+m
 variance=n*m/12*((N+1)-sum(t*t*t-t for t in counts.values())/(N*(N-1)))
 if variance==0:return u,1.
 z=(max(u,n*m-u)-n*m/2-.5)/math.sqrt(variance)
 return u,min(1.,math.erfc(z/math.sqrt(2)))
def programs(logx,patients,program_sets):
 scores=pd.DataFrame(index=logx.index);coverage=[];gene_rows=[]
 for name,gs in program_sets.items():
  present=[g for g in gs if g in logx.columns];scores[name]=np.nan
  for patient in sorted(set(patients)):
   mask=np.asarray(patients)==patient;v=logx.loc[mask,present];variable=sum(v[g].nunique()>1 for g in present)
   eligible=len(present)>=max(3,math.ceil(.8*len(gs))) and variable>=3
   if eligible:scores.loc[mask,name]=((v.rank(axis=0,method='average')-.5)/len(v)).mean(axis=1).to_numpy()
   reason='OK' if eligible else ('GENE_COVERAGE_LT_FROZEN_RULE' if len(present)<max(3,math.ceil(.8*len(gs))) else 'LT3_VARIABLE_GENES_IN_PATIENT_FULL_CD8')
   coverage.append({'patient':patient,'program':name,'N_reference':len(v),'defined_genes':len(gs),'measured_genes':len(present),'variable_genes':variable,'eligible':eligible,'reason':reason})
   for g in gs:gene_rows.append({'patient':patient,'program':name,'gene':g,'measured':g in present,'variable_in_full_CD8':bool(v[g].nunique()>1) if g in present else False})
 return scores,pd.DataFrame(coverage),pd.DataFrame(gene_rows)
def aggregate(cells,patient_map,features,cov):
 out=[];long=[]
 for p,group in patient_map.items():
  d=cells[cells.patient==p];ab=d[d.layer.isin(['A','B'])];n=len(d)
  row={'patient':p,'stability':group,'N_CD8':n,'n_A':sum(d.layer=='A'),'n_B':sum(d.layer=='B'),'n_C':sum(d.layer=='C'),'n_U':sum(d.layer=='U'),'n_AB':len(ab)}
  row.update(A_pct=100*row['n_A']/n if n else np.nan,B_pct=100*row['n_B']/n if n else np.nan)
  for k in ['A_pct','B_pct']:
   long.append({'patient':p,'stability':group,'endpoint':k,'value':row[k],'N_CD8':n,'n_AB':len(ab),'n_score_cells':n,'reason':'OK' if n else 'NO_CD8_DENOMINATOR'})
  for k in features:
   vals=ab[k].dropna();valid=len(vals)
   if not n:reason='NO_CD8_DENOMINATOR'
   elif not len(ab):reason='NO_AB_CELLS'
   elif not valid:reason=str(cov.loc[(cov.patient==p)&(cov.program==k),'reason'].iloc[0])
   else:reason='OK'
   row[k]=float(vals.mean()) if valid else np.nan
   long.append({'patient':p,'stability':group,'endpoint':k,'value':row[k],'N_CD8':n,'n_AB':len(ab),'n_score_cells':valid,'reason':reason})
  out.append(row)
 return pd.DataFrame(out),pd.DataFrame(long)
def comparisons(patient,features):
 output=[]
 for family,cols in [('proportions',['A_pct','B_pct']),('programs',features)]:
  sub=[]
  for col in cols:
   a=patient.loc[patient.stability=='unstable',col].dropna().to_numpy(float);b=patient.loc[patient.stability=='stable',col].dropna().to_numpy(float)
   ties=len(np.r_[a,b])-len(np.unique(np.r_[a,b]));method='exact' if min(len(a),len(b))<=8 and not ties else 'asymptotic'
   r={'endpoint':col,'family':family,'n_unstable':len(a),'n_stable':len(b),'n_missing':len(patient)-len(a)-len(b),'alternative':'two-sided','method_requested':'auto','method_used':method,'ties_excess_observations':ties,'use_continuity':True,'continuity_applied':method=='asymptotic','status':'EVALUABLE' if len(a) and len(b) else 'GROUP_HAS_NO_EVALUABLE_PATIENTS'}
   for label,v in [('unstable',a),('stable',b)]:
    for stat,fun in [('median',np.median),('mean',np.mean),('q25',lambda z:np.quantile(z,.25)),('q75',lambda z:np.quantile(z,.75))]:r[f'{label}_{stat}']=float(fun(v)) if len(v) else np.nan
   if len(a) and len(b):
    result=stats.mannwhitneyu(a,b,alternative='two-sided',method='auto',use_continuity=True)
    r.update(U=float(result.statistic),p=float(result.pvalue),median_difference=float(np.median(a)-np.median(b)),rank_biserial=float(2*result.statistic/(len(a)*len(b))-1),effect_direction='unstable minus stable',effect_unit='percentage points' if family=='proportions' else 'patient-relative score')
   else:r.update(U=np.nan,p=np.nan,median_difference=np.nan,rank_biserial=np.nan,effect_direction='unstable minus stable',effect_unit='percentage points' if family=='proportions' else 'patient-relative score',method_used='NOT_RUN',continuity_applied=False)
   sub.append(r)
  qs=bh_fixed([r['p'] for r in sub])
  for r,q in zip(sub,qs):r.update(q=q,BH_family_n=len(cols),raw_P_lt_05=bool(r['p']<.05),BH_q_lt_05=bool(q<.05));output.append(r)
 return pd.DataFrame(output)
def col(g,k):
 d=g[k]
 if isinstance(d,h5py.Group):
  assert d.attrs.get('encoding-type')=='categorical'
  cats=col(d,'categories');return np.array([cats[i] if i>=0 else None for i in d['codes'][()]],object)
 return d.asstr()[()] if h5py.check_string_dtype(d.dtype) is not None else d[()]
def frame(g):return pd.DataFrame({k:col(g,k) for k in g.attrs['column-order']},index=col(g,g.attrs['_index']))
def extract_counts(g,rows,columns,n):
 assert g.attrs['encoding-type']=='csc_matrix'
 totals=np.zeros(n,dtype=np.float64)
 for start in range(0,len(g['data']),1_000_000):
  ids=g['indices'][start:start+1_000_000];v=g['data'][start:start+1_000_000]
  assert np.isfinite(v).all() and (v>=0).all() and np.equal(v,np.floor(v)).all()
  totals+=np.bincount(ids,weights=v,minlength=n)
 out=np.zeros((len(rows),len(columns)),float);ptr=g['indptr'][()]
 lookup=np.full(n,-1,int);lookup[rows]=np.arange(len(rows))
 for k,j in enumerate(columns):
  ids=g['indices'][ptr[j]:ptr[j+1]];v=g['data'][ptr[j]:ptr[j+1]];dest=lookup[ids];mask=dest>=0
  np.add.at(out[:,k],dest[mask],v[mask])
 return out,totals[rows]
def draw(patient,tests,features,folder,prefix=''):
 titles={'A_pct':'A / CD8 (%)','B_pct':'B / CD8 (%)','D_memory_progenitor_associated':'Memory / progenitor','D_cytotoxic':'Cytotoxic','D_exhaustion_associated':'Exhaustion-associated','D_MYC':'MYC','D_central_memory':'Central memory','D_Tpex':'Tpex-associated'}
 for fname,cols,shape in [('01_AB_proportions',['A_pct','B_pct'],(1,2)),('02_six_programs',features,(2,3))]:
  fig,axes=plt.subplots(*shape,figsize=(13,5.5) if shape==(1,2) else (17,10.5),squeeze=False)
  for ax,k in zip(axes.flat,cols):
   test=tests[tests.endpoint==k].iloc[0]
   for x,(group,color) in enumerate([('stable','#286692'),('unstable','#bb6245')]):
    d=patient[patient.stability==group].sort_values('patient',key=lambda s:s.str.extract(r'(\d+)')[0].astype(int))
    good=d[d[k].notna()];missing=d[d[k].isna()];offset=np.linspace(-.22,.22,len(good)) if len(good)>1 else np.array([0.])
    for (_,r),off in zip(good.iterrows(),offset):
     ax.scatter(x+off,r[k],color=color,s=30,zorder=3);ax.annotate(r.patient.replace('CAR',''),(x+off,r[k]),xytext=(3,5),textcoords='offset points',fontsize=8)
    if len(good):ax.hlines(good[k].median(),x-.28,x+.28,color=color,lw=2.4)
    text='NA: '+','.join(missing.patient.str.replace('CAR','',regex=False)) if len(missing) else 'NA: none'
    ax.text(x,.015,text,transform=ax.get_xaxis_transform(),ha='center',fontsize=8)
   ax.set_xticks([0,1],['Stable','Unstable']);ax.set_xlim(-.6,1.6);ax.set_title(titles.get(k,k));ax.margins(y=.20)
   ax.text(.02,.98,f"n(S/U)={int(test.n_stable)}/{int(test.n_unstable)}\nP={test.p:.4g}; BH q={test.q:.4g}\nMedian diff(U-S)={test.median_difference:+.4g}",transform=ax.transAxes,va='top',fontsize=9,bbox=dict(facecolor='white',alpha=.8,edgecolor='none'))
   ax.grid(axis='y',alpha=.18);ax.spines[['top','right']].set_visible(False)
  fig.suptitle('Pauli: plaque stability and frozen CD8 states',fontsize=18)
  fig.text(.02,.015,'Source: author final H5AD, approved 752-cell broad CD8 entry; each dot = one patient (labels = CAR ID).\nTwo-sided Mann-Whitney U, auto exact/asymptotic; separate BH families (2 proportions / 6 programs). v1 | 2026-10-17',fontsize=9)
  fig.tight_layout(rect=[0,.065,1,.95]);fig.savefig(folder/(prefix+fname+'.png'),dpi=160);fig.savefig(folder/(prefix+fname+'.pdf'));plt.close(fig)
def prepare():
 assert not (RUN/'inputs/config.json').exists(),'Config already frozen'
 for x in ['inputs','tables','figures','reports','receipts','administrative_before']: (RUN/x).mkdir(exist_ok=True,parents=True)
 for p in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:shutil.copyfile(ROOT/p,RUN/'administrative_before'/p)
 for p in [BASE/'README.md',BASE/'inputs/config.json',BASE/'reports/DENOMINATOR_RECOMMENDATION.md',BASE/'receipts/entry_gate.json']:
  shutil.copyfile(p,RUN/'administrative_before'/p.name)
 cfg=jread(BASE/'inputs/config.json');cfg.update(entry_version='AUTHOR_CONTEXT_BROAD_STATE_20261013_PLAQUE',entry_list=LEDGER.relative_to(ROOT).as_posix(),entry_sha256=sha(LEDGER),entry_gate='APPROVED_752_PLAQUE',scientific_execution_started=False)
 cfg.update(expected_cells=752,expected_isolated=46,normalization='log1p(10000*cellbender_gene/full_28816_gene_library)',AB_z_reference='all 752 entry cells cell-weighted; ddof=1',AB_quantile_reference='all entry cells within patient; linear/type7; inclusive',no_strict_core_filter=True)
 cfg['software_versions']={m.__name__:m.__version__ for m in [np,pd,scipy,h5py,matplotlib]};cfg['software_python']=sys.version;cfg['memory_budget_GiB']=2
 dump(RUN/'inputs/config.json',cfg)
 source=[H5,LEDGER,ABPATH,ROOT/'results/tables/HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01_design_spec_v1.json',ROOT/'results/HUMAN_GSE314596_ADT_RNA_01_v1/config.json',ROOT/'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/config.json',ROOT/'scripts/HUMAN_GSE314596_ADT_RNA_01_v1/adt_bounded_prepare.R',ROOT/'reports/HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01_controller_decision_v1.md',ROOT/'reports/planning/PAULI_CODE_REUSE_20261017_v1/tables/plaque_patient_CD8_coverage.csv',RUN/'inputs/AUTHORIZATION_752.md',RUN/'inputs/config.json']
 manifest=[{'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)} for p in source]
 dump(RUN/'inputs/scientific_input_manifest.json',manifest)
 check('frozen_H5_SHA',manifest[0]['sha256']==cfg['source_object_sha256'])
 shutil.copyfile(ABPATH,RUN/'inputs/original_AB_implementation.py')
 log('CONFIG_AND_AUTHORIZATION_752_FROZEN',inputs=len(manifest),versions=cfg['software_versions'])
def preflight():
 cfg=config();features=list(cfg['programs']);genes=list(dict.fromkeys(AB.GENES+sum(list(cfg['programs'].values()),[])))
 rng=np.random.default_rng(20261017);raw=pd.DataFrame(rng.poisson(.8,(42,len(genes))),columns=genes)
 patients=np.array(['S1']*15+['S2']*1+['U1']*15+['U2']*11)
 raw.loc[15,:]=0;raw.loc[15,'LTB']=1
 ln=np.log1p(raw.div(raw.sum(axis=1)+25,axis=0)*10000)
 labels,_,_,_=AB.assign_layers(ln[AB.GENES],raw[AB.GENES],patients)
 check('frozen_AB_vs_scalar_independent',np.array_equal(labels.layer.to_numpy(),AB.independent_labels(ln[AB.GENES],raw[AB.GENES],patients)))
 sc,cov,_=programs(ln,patients,cfg['programs']);cells=pd.concat([pd.DataFrame({'patient':patients,'layer':labels.layer}),sc],axis=1)
 pp,long=aggregate(cells,{'S1':'stable','S2':'stable','S0':'stable','U1':'unstable','U2':'unstable'},features,cov);tt=comparisons(pp,features)
 check('all_eight_fixed_tests',len(tt)==8 and list(tt.BH_family_n)==[2]*2+[6]*6)
 check('zero_denominator_NA',pp.loc[pp.patient=='S0','A_pct'].isna().all())
 check('no_AB_program_NA',pp.loc[pp.patient=='S2',features].isna().all().all())
 check('valid_no_candidate_ratio_zero',pp.loc[pp.patient=='S2','A_pct'].iloc[0]==0 and pp.loc[pp.patient=='S2','B_pct'].iloc[0]==0)
 check('single_cell_variable_gate',not cov.loc[cov.patient=='S2','eligible'].any())
 check('constant_midrank',np.all((stats.rankdata([0,0,0])-.5)/3==.5))
 check('missing_BH_fixed_family',np.allclose(bh_fixed([.01,.04,np.nan,np.nan,np.nan,np.nan])[:2],[.06,.12]))
 check('missing_BH_output_NA',np.isnan(bh_fixed([.01,np.nan])[1]))
 for name,x,y,method in [('no_ties',[1,2,3],[4,5,6,7],'exact'),('ties',[0,0,2],[0,3,4,4],'asymptotic'),('constant',[0,0,0],[0,0,0],'asymptotic')]:
  u,p=independent_p(x,y,method);r=stats.mannwhitneyu(x,y,alternative='two-sided',method='auto',use_continuity=True);check('independent_MWU_'+name,abs(r.statistic-u)<1e-12 and abs(r.pvalue-p)<1e-12)
 from scipy.sparse import csc_matrix
 fixture=np.array([[0,2,3],[1,0,5],[7,1,0]]);sp=csc_matrix(fixture)
 with h5py.File(RUN/'receipts/synthetic_sparse.h5','w') as f:
  g=f.create_group('cellbender');g.attrs['encoding-type']='csc_matrix'
  for key,val in [('data',sp.data),('indices',sp.indices),('indptr',sp.indptr)]:g.create_dataset(key,data=val)
 with h5py.File(RUN/'receipts/synthetic_sparse.h5','r') as f:v,total=extract_counts(f['cellbender'],np.array([2,0]),[2,0],3)
 check('CSC_rows_columns_exact',np.array_equal(v,fixture[[2,0]][:,[2,0]]))
 check('full_library_not_panel_library',np.array_equal(total,fixture.sum(axis=1)[[2,0]]))
 draw(pp,tt,features,RUN/'receipts',prefix='synthetic_')
 check('plot_chain_png_pdf',all((RUN/'receipts'/('synthetic_'+name+ext)).stat().st_size>1000 for name in ['01_AB_proportions','02_six_programs'] for ext in ['.png','.pdf']))
 check('single_thread',all(r['num_threads']==1 for r in threadpool_info()))
 dump(RUN/'receipts/preflight.json',{'status':'PASS','utc':now(),'script_sha256':sha(__file__),'AB_source_sha256':sha(ABPATH),'config_sha256':sha(RUN/'inputs/config.json'),'versions':cfg['software_versions'],'executable':sys.executable,'threads':threadpool_info(),'package_paths':{m.__name__:m.__file__ for m in [np,pd,scipy,h5py,matplotlib]},'research_expression_read':False,'checks':CHECKS})
 log('FULL_SYNTHETIC_PREFLIGHT_PASS',checks=len(CHECKS),new_installs=0)
def run():
 cfg=config();pre=jread(RUN/'receipts/preflight.json');assert pre['status']=='PASS' and pre['script_sha256']==sha(__file__) and pre['config_sha256']==sha(RUN/'inputs/config.json')
 assert not (RUN/'receipts/computation_complete.json').exists(),'Formal computation already complete'
 for r in jread(RUN/'inputs/scientific_input_manifest.json'):check('pre_input_'+r['path'],sha(ROOT/r['path'])==r['sha256'])
 log('FORMAL_COMPUTATION_START',workers=1,threads=1)
 ld=pd.read_csv(LEDGER,keep_default_na=False);pl=ld[ld.condition=='Plaque'];accepted=pl[pl.broad_entry_accepted.astype(str).str.lower()=='true'].copy();isolated=pl[pl.broad_entry_accepted.astype(str).str.lower()!='true'].copy()
 check('798_author_752_accepted_46_isolated',len(pl)==798 and len(accepted)==752 and len(isolated)==46)
 check('unique_accepted_keys',accepted.cell_key.is_unique)
 table('entry_752_with_evidence.csv',accepted);table('isolated_46_conflict_evidence.csv',isolated)
 features=list(cfg['programs']);requested=list(dict.fromkeys(AB.GENES+sum(list(cfg['programs'].values()),[])))
 with h5py.File(H5,'r') as f:
  obs=frame(f['obs']);var=frame(f['var']);check('H5_shape',len(obs)==14641 and len(var)==28816)
  obs['cell_key']=obs.original_sample.astype(str)+'|'+obs.index.astype(str);check('composite_keys_unique',obs.cell_key.is_unique)
  indexed=obs.set_index('cell_key',drop=False);chosen=indexed.loc[accepted.cell_key].copy();positions=pd.Index(obs.cell_key).get_indexer(accepted.cell_key)
  check('accepted_Plaque_keys_match',np.all(positions>=0) and (chosen.condition=='Plaque').all() and chosen.patient.to_list()==accepted.patient.to_list())
  check('author_CD8_context',chosen.final_high_level_celltype.eq('T-cell').all() and chosen.final_low_level_celltype.isin(['CD8_TEM','CD8_TEFF']).all())
  mapping=[];present=[];cols=[]
  for gene in requested:
   ids=np.flatnonzero(var.HGNC_NAME.to_numpy()==gene);state='UNIQUE_EXACT' if len(ids)==1 else ('MISSING' if len(ids)==0 else 'AMBIGUOUS')
   mapping.append({'gene':gene,'mapping':state,'n_matches':len(ids),'gene_id':str(var.index[ids[0]]) if len(ids)==1 else ''})
   if len(ids)==1:present.append(gene);cols.append(ids[0])
  check('AB_all_16_exact',set(AB.GENES)<=set(present));table('gene_mapping.csv',mapping)
  matrix,library=extract_counts(f['layers/cellbender'],positions,cols,len(obs))
 check('positive_library',np.all(library>0));check('library_matches_existing_sidecar',np.array_equal(library,accepted.existing_count_total.to_numpy(float)))
 raw=pd.DataFrame(matrix,index=accepted.cell_key,columns=present);ln=np.log1p(raw.div(library,axis=0)*10000)
 meta=chosen[['cell_key','patient','condition','original_sample','final_low_level_celltype']].reset_index(drop=True);meta['cell_key']=accepted.cell_key.to_numpy();meta['full_gene_UMI']=library
 patient_map={p:('stable' if p in cfg['stable'] else 'unstable') for p in sorted(cfg['stable']+cfg['unstable'],key=lambda s:int(s[3:]))}
 check('17_patients_fixed',set(meta.patient)==set(patient_map));meta['stability']=meta.patient.map(patient_map)
 check('one_Plaque_sample_per_patient',meta.groupby('patient').original_sample.nunique().eq(1).all())
 np.savez_compressed(RUN/'tables/extracted_required_counts.npz',counts=matrix,library=library,genes=np.array(present),cell_keys=accepted.cell_key.to_numpy(dtype=str),patients=meta.patient.to_numpy(dtype=str))
 table('cell_metadata.csv',meta)
 log('EXPRESSION_EXTRACTION_COMPLETE',cells=len(raw),genes=len(present),H5_reads=1)
 layers,mu,sd,thresholds=AB.assign_layers(ln[AB.GENES],raw[AB.GENES],meta.patient.to_numpy());table('AB_gene_z_reference.csv',pd.DataFrame({'gene':mu.index,'mean_logCP10K':mu,'sd_logCP10K_ddof1':sd}).reset_index(drop=True));table('AB_patient_thresholds.csv',thresholds)
 scores,cov,gene_cov=programs(ln,meta.patient.to_numpy(),cfg['programs']);table('program_patient_eligibility.csv',cov);table('program_gene_patient_coverage.csv',gene_cov)
 cells=pd.concat([meta,layers.drop(columns='patient_unit').reset_index(drop=True),scores.reset_index(drop=True)],axis=1)
 cells=cells.merge(accepted[['cell_key','evidence_stratum','raw_conflict','doublet_score_warning']],on='cell_key',validate='one_to_one',sort=False)
 table('cell_ABCU_program_scores.csv',cells)
 pp,long=aggregate(cells,patient_map,features,cov);table('patient_endpoints.csv',pp);table('patient_endpoints_long.csv',long)
 tests=comparisons(pp,features);table('all_8_tests_with_BH.csv',tests)
 draw(pp,tests,features,RUN/'figures')
 table('execution_checks.csv',CHECKS)
 dump(RUN/'receipts/computation_complete.json',{'status':'COMPUTATION_COMPLETE_PENDING_INDEPENDENT_VERIFICATION','utc':now(),'script_sha256':sha(__file__),'cells':len(cells),'patients':len(pp),'counts':{k:int((cells.layer==k).sum()) for k in ['A','B','C','U']},'H5_expression_reads':1,'clinical_tests':len(tests),'new_models_other_than_approved_MWU':0})
 log('FORMAL_COMPUTATION_COMPLETE',counts=cells.layer.value_counts().to_dict(),tests=len(tests))
 print(tests[['endpoint','n_stable','n_unstable','median_difference','p','q','method_used']].to_string(index=False))
def verify():
 cfg=config();assert (RUN/'receipts/computation_complete.json').exists()
 archive=np.load(RUN/'tables/extracted_required_counts.npz');raw=pd.DataFrame(archive['counts'],columns=archive['genes'],index=archive['cell_keys']);ln=np.log1p(raw.div(archive['library'],axis=0)*10000)
 cells=pd.read_csv(RUN/'tables/cell_ABCU_program_scores.csv');pp=pd.read_csv(RUN/'tables/patient_endpoints.csv');tt=pd.read_csv(RUN/'tables/all_8_tests_with_BH.csv');coverage=pd.read_csv(RUN/'tables/program_patient_eligibility.csv');long=pd.read_csv(RUN/'tables/patient_endpoints_long.csv')
 check('all752_original_AB_independent_scalar',np.array_equal(AB.independent_labels(ln[AB.GENES],raw[AB.GENES],archive['patients']),cells.layer.to_numpy()))
 check('all752_export_order',np.array_equal(cells.cell_key.to_numpy(),archive['cell_keys']))
 check('all17_group_map',set(pp.loc[pp.stability=='stable','patient'])==set(cfg['stable']) and set(pp.loc[pp.stability=='unstable','patient'])==set(cfg['unstable']))
 for name,gs in cfg['programs'].items():
  present=[g for g in gs if g in ln.columns]
  for p in pp.patient:
   mask=archive['patients']==p;v=ln.loc[mask,present];vr=sum(len(set(v[g]))>1 for g in present);eligible=len(present)>=max(3,math.ceil(.8*len(gs))) and vr>=3
   check('program_eligibility_'+name+'_'+p,bool(coverage.loc[(coverage.patient==p)&(coverage.program==name),'eligible'].iloc[0])==eligible)
   actual=cells.loc[mask,name].to_numpy()
   if eligible:
    expected=[]
    for _,r in v.iterrows():
     ranks=[]
     for g in present:
      ordered=sorted(v[g].tolist());ranks.append((bisect.bisect_left(ordered,r[g])+bisect.bisect_right(ordered,r[g]))/(2*len(ordered)))
     expected.append(math.fsum(ranks)/len(ranks))
    check('program_values_sorted_bisect_'+name+'_'+p,np.allclose(actual,expected,rtol=0,atol=5e-15))
   else:check('program_NA_'+name+'_'+p,np.isnan(actual).all())
 for _,r in pp.iterrows():
  d=cells[cells.patient==r.patient];ab=d[d.layer.isin(['A','B'])]
  check('patient_denominator_'+r.patient,int(r.N_CD8)==len(d))
  for k in ['A','B','C','U']:check('count_'+r.patient+'_'+k,int(r['n_'+k])==sum(d.layer==k))
  for k in ['A','B']:check('proportion_'+r.patient+'_'+k,abs(r[k+'_pct']-100*sum(d.layer==k)/len(d))<1e-12)
  for k in cfg['programs']:
   values=ab[k].dropna().tolist();expected=math.fsum(values)/len(values) if values else np.nan
   check('AB_mean_'+r.patient+'_'+k,np.isclose(r[k],expected,rtol=0,atol=5e-15,equal_nan=True))
  check('sum_ABCU_'+r.patient,int(r.n_A+r.n_B+r.n_C+r.n_U)==int(r.N_CD8))
 for _,r in tt.iterrows():
  x=pp.loc[pp.stability=='unstable',r.endpoint].dropna().tolist();y=pp.loc[pp.stability=='stable',r.endpoint].dropna().tolist()
  check('test_n_'+r.endpoint,len(x)==r.n_unstable and len(y)==r.n_stable)
  if x and y:
   u,p=independent_p(x,y,r.method_used);check('independent_rankU_P_'+r.endpoint,abs(u-r.U)<1e-12 and abs(p-r.p)<1e-12)
   check('median_effect_'+r.endpoint,abs(float(np.median(x)-np.median(y))-r.median_difference)<1e-12)
  else:check('unavailable_test_NA_'+r.endpoint,pd.isna(r.p) and pd.isna(r.q))
 for family,m in [('proportions',2),('programs',6)]:
  sub=tt[tt.family==family];pvals=[1 if pd.isna(p) else float(p) for p in sub.p];order=sorted(range(m),key=lambda i:pvals[i]);expected=[None]*m
  for rank,i in enumerate(order):expected[i]=min(1.,min(m*pvals[order[j]]/(j+1) for j in range(rank,m)))
  check('independent_BH_'+family,all(pd.isna(r.p) and pd.isna(r.q) or abs(r.q-expected[i])<1e-12 for i,(_,r) in enumerate(sub.iterrows())))
 check('full_patient_endpoint_grid',len(long)==17*8 and not long.duplicated(['patient','endpoint']).any())
 post=[]
 for r in jread(RUN/'inputs/scientific_input_manifest.json'):
  h=sha(ROOT/r['path']);check('post_hash_'+r['path'],h==r['sha256']);post.append({**r,'post_sha256':h,'unchanged':h==r['sha256']})
 table('scientific_input_pre_post.csv',post);table('independent_verification.csv',CHECKS)
 dump(RUN/'receipts/verification.json',{'status':'PASS','utc':now(),'checks':len(CHECKS),'scope':'separate scalar AB; bisect midrank; full patient aggregation; pair-count U and independent exact-enumeration/normal-tail P; separate BH formula; source hashes','same_executor':True,'not_external_reviewer':True,'expression_reopened':False})
 log('INDEPENDENT_ARITHMETIC_VERIFICATION_PASS',checks=len(CHECKS))

if __name__=='__main__':
 try:globals()[sys.argv[1]]()
 except Exception:
  RUN.mkdir(exist_ok=True,parents=True)
  with (RUN/'failures.log').open('a',encoding='utf-8') as f:f.write(now()+'\n'+traceback.format_exc()+'\n')
  if CHECKS:pd.DataFrame(CHECKS).to_csv(RUN/('checks_at_failure_'+sys.argv[1]+'.csv'),index=False)
  raise
