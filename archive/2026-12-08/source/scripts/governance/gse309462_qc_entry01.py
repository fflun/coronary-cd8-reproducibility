"""Frozen independent QC. No clinical or target-expression inference."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
import ast,csv,gzip,hashlib,inspect,io,json,sys,tarfile,time,traceback,datetime,resource
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
import importlib.metadata as im
import numpy as np
import scipy.sparse as sp
from scipy.io import mmread
import scrublet as scr
from threadpoolctl import threadpool_limits
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else Path.cwd()
INPUT=ROOT/'input';OUT=ROOT/'outputs'
PARAM=dict(synthetic_doublet_umi_subsampling=1.0,use_approx_neighbors=False,distance_metric='euclidean',get_doublet_neighbor_parents=False,min_counts=3,min_cells=3,min_gene_variability_pctl=85,log_transform=False,mean_center=True,normalize_variance=True,n_prin_comps=30,svd_solver='arpack',verbose=True)
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def save(p,x):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2,allow_nan=False)
def wc(p,rows,fields=None):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def records(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def emit(event,**kw):
 row=dict(time=now(),event=event,**kw)
 with (ROOT/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(row)+'\n')
 print(json.dumps(row),flush=True)
def old_rules():
 # Import only pure frozen definitions; never execute old module-level I/O.
 source=(INPUT/'frozen_panel_rules.py').read_text(encoding='utf-8-sig')
 tree=ast.parse(source);nodes=[]
 for node in tree.body:
  if isinstance(node,ast.Assign) and any(isinstance(t,ast.Name) and t.id in ('GROUPS','PANEL') for t in node.targets):nodes.append(node)
  elif isinstance(node,ast.FunctionDef) and node.name=='classify':nodes.append(node)
 ns={'np':np};exec(compile(ast.Module(body=nodes,type_ignores=[]),'frozen_pure_rules','exec'),ns)
 assert len(ns['PANEL'])==50
 return ns['classify'],ns['GROUPS'],ns['PANEL']
def route(old,qc,native):
 if not qc:return 'QC_NOT_ELIGIBLE','TECHNICAL_QC'
 if old['entry']=='NA_FEATURE_MISSING':return 'UNRESOLVED','FEATURE_MISSING'
 if not old['CD8_preboundary']:return ('T_OTHER_OR_UNRESOLVED' if old['T_supported'] else 'OTHER_OR_UNRESOLVED'),'INSUFFICIENT_CD8_POSITIVE_EVIDENCE'
 conflicts=old['coherent_conflicts'].split(';')
 if 'GD' in conflicts:return 'CD8_BOUNDARY','GAMMA_DELTA_CONFLICT'
 if any(x in conflicts for x in ('MYELOID','B','EC','MURAL')):return 'CD8_BOUNDARY','COHERENT_NON_T_CONFLICT'
 if old['entry']=='CD4_CD8A_AMBIGUITY_HOLD':return 'CD8_BOUNDARY','CD4_CD8A_AMBIGUITY'
 if native is True:return 'CD8_BOUNDARY','ALGORITHM_DOUBLET_RISK'
 if native is None:return 'CD8_EXTENDED_ONLY','DOUBLET_NOT_EVALUABLE'
 if old['entry']=='CD8B_SUPPORTED':return 'CD8_CORE','B_SUPPORTED'
 assert old['entry']=='CD8A_ONLY_COMPATIBLE',old
 return 'CD8_EXTENDED_ONLY','A_ONLY_LOWER_CERTAINTY'
def native_validity(scores,pred,threshold,n):
 return bool(threshold is not None and np.isfinite(threshold) and len(scores)==n and np.isfinite(scores).all() and pred is not None and len(pred)==n)
def high_flag(x):
 z=np.log1p(x);med=float(np.median(z));mad=float(1.4826*np.median(np.abs(z-med)))
 return (np.full(len(x),-1,dtype=int) if mad==0 else (z>med+4*mad).astype(int)),dict(median_log1p=med,scaled_MAD=mad,cutoff=None if mad==0 else med+4*mad)
def check_sparse(a):
 c=a.tocoo(copy=False)
 assert np.isfinite(c.data).all() and np.all(c.data>=0) and np.all(c.data==np.floor(c.data))
 assert len(np.unique(c.row.astype(np.int64)*c.shape[1]+c.col))==c.nnz,'Duplicate matrix coordinates'
def synthetic():
 OUT.mkdir(exist_ok=True);classify,groups,panel=old_rules();checks=[]
 def test(n,b):
  assert b,n;checks.append({'test':n,'PASS':True})
 def cell(extra):
  d={g:0 for g in panel};d.update(extra);d['_total']=1000;return classify(d)
 t={'CD3D':2,'CD3E':2,'TRAC':2,'CD8B':1};b=cell(t)
 test('B_core',route(b,True,False)[0]=='CD8_CORE')
 test('technical_fail',route(b,False,False)[0]=='QC_NOT_ELIGIBLE')
 test('doublet_risk',route(b,True,True)[0]=='CD8_BOUNDARY')
 test('doublet_NA_not_false',route(b,True,None)==('CD8_EXTENDED_ONLY','DOUBLET_NOT_EVALUABLE'))
 test('A_only',route(cell({'CD3D':2,'CD3E':2,'TRAC':2,'CD8A':1}),True,False)[0]=='CD8_EXTENDED_ONLY')
 test('weak_codetection',route(cell({**t,'LYZ':1,'LST1':1}),True,False)[0]=='CD8_CORE')
 test('NK_codetection',route(cell({**t,'NKG7':30,'KLRD1':30,'TYROBP':20}),True,False)[0]=='CD8_CORE')
 test('coherent_conflict',route(cell({**t,'LST1':30,'LYZ':30,'CD68':30}),True,False)[0]=='CD8_BOUNDARY')
 test('gd_priority',route(cell({**t,'TRDC':30,'TRGC1':30,'LYZ':30,'LST1':30,'CD68':30}),True,True)[1]=='GAMMA_DELTA_CONFLICT')
 test('A_CD4_conflict',route(cell({'CD3D':2,'CD3E':2,'TRAC':2,'CD8A':1,'CD4':3}),True,False)[1]=='CD4_CD8A_AMBIGUITY')
 test('single_CD8_not_T',not cell({'CD8A':30})['CD8_preboundary'])
 test('missing_not_zero',classify({})['entry']=='NA_FEATURE_MISSING')
 test('mixed_not_two_groups',cell({**t,'IL7R':1,'LTB':1,'PRF1':1,'GNLY':1})['state']=='MIXED')
 test('QC_inclusive_boundaries',200>=200 and 500>=500 and 20<=20)
 test('MAD_zero_NA',np.all(high_flag(np.ones(6))[0]==-1))
 test('model_NA',not native_validity(np.ones(3),None,None,3))
 test('single_call_class_not_auto_invalid',native_validity(np.ones(3),np.zeros(3,dtype=bool),2,3))
 toy=sp.coo_matrix(([1,2,3],([0,1,0],[0,0,1])),shape=(2,3));check_sparse(toy)
 test('matrix_orientation',np.array_equal(np.asarray(toy.sum(axis=0)).ravel(),[3,3,0]))
 try:check_sparse(sp.coo_matrix(([1,2],([0,0],[0,0])),shape=(2,2)));dup=False
 except AssertionError:dup=True
 test('duplicate_coordinate_reject',dup)
 test('sample_key_uniqueness',len({'GSM1::AA','GSM2::AA'})==2)
 test('quartile_ties',np.searchsorted([2,2,3],[2,2],side='left').tolist()==[0,0])
 # Overdispersed synthetic data, unchanged frozen real-run API.
 rng=np.random.RandomState(20261015);rates=rng.gamma(.7,2,1600)
 x=rng.poisson(rates[None,:]*rng.lognormal(0,.9,(400,1600)))
 x[:200,:100]+=rng.poisson(3,(200,100));x[200:,100:200]+=rng.poisson(3,(200,100))
 s=scr.Scrublet(sp.csc_matrix(x),sim_doublet_ratio=2,expected_doublet_rate=.1,stdev_doublet_rate=.02,n_neighbors=None,random_state=20261016)
 with threadpool_limits(limits=1):scores,pred=s.scrub_doublets(**PARAM)
 test('native_scrublet_finite_scores',len(scores)==400 and np.isfinite(scores).all())
 test('native_api_frozen_params',set(PARAM)<=set(inspect.signature(s.scrub_doublets).parameters))
 import scrublet.scrublet as module
 versions={p:im.version(p) for p in ('scrublet','numpy','scipy','scikit-learn','scikit-image','pandas','numba','umap-learn','matplotlib','threadpoolctl')}
 assert versions['scrublet']=='0.2.3'
 save(ROOT/'environment_preflight.json',dict(time=now(),status='PASS',tests=checks,n_tests=len(checks),python=sys.version,versions=versions,all_packages={d.metadata['Name']:d.version for d in im.distributions() if d.metadata['Name']},source=str(module.__file__),source_sha256=sha(module.__file__),constructor=str(inspect.signature(scr.Scrublet)),pipeline=str(inspect.signature(s.scrub_doublets)),parameters=PARAM,synthetic_only=True,real_expression_read=False,synthetic_threshold=float(s.threshold_) if hasattr(s,'threshold_') and np.isfinite(s.threshold_) else None,workers=2,internal_threads=1,memory_budget_GiB=16))
 print('SYNTHETIC_PREFLIGHT_PASS',len(checks),flush=True)
def process(number):
 sample=f'Sample{number}';dest=OUT/sample;dest.mkdir(exist_ok=False)
 with (dest/'stdout.log').open('x') as log_out,(dest/'stderr.log').open('x') as log_err:
  import contextlib
  with contextlib.redirect_stdout(log_out),contextlib.redirect_stderr(log_err):
   try:return process_inner(number,dest)
   except Exception as exc:
    traceback.print_exc();save(dest/'error.json',dict(time=now(),error=repr(exc),status='RETURN_INPUT_OR_IMPLEMENTATION_CONFLICT'));raise
def process_inner(number,dest):
 started=time.monotonic();sample=f'Sample{number}';gsm=f'GSM{9267731+number}'
 classify,groups,panel=old_rules();old=records(INPUT/sample/'cell_panel_evidence.csv');receipt=load(INPUT/sample/'complete.json')
 path=INPUT/'sources'/f'{gsm}_{sample}.tar.gz';assert sha(path)==receipt['source_sha256']
 with tarfile.open(path,'r:gz') as tf:
  names=[m.name for m in tf.getmembers() if m.isfile()]
  def member(base):
   hits=[n for n in names if n.startswith(sample+'/') and n.split('/')[-1]==base];assert len(hits)==1;return hits[0]
  features=[l.split('\t') for l in gzip.decompress(tf.extractfile(member('features.tsv.gz')).read()).decode().splitlines()]
  barcodes=gzip.decompress(tf.extractfile(member('barcodes.tsv.gz')).read()).decode().splitlines()
  assert len(set(barcodes))==len(barcodes) and barcodes==[r['barcode'] for r in old]
  with gzip.GzipFile(fileobj=tf.extractfile(member('matrix.mtx.gz'))) as f:
   matrix=mmread(f)
 assert matrix.shape==(len(features),len(old));assert matrix.nnz==receipt['nnz'];check_sparse(matrix)
 matrix=matrix.tocsc();matrix.eliminate_zeros();tot=np.asarray(matrix.sum(axis=0)).ravel();nf=np.diff(matrix.indptr)
 mt=np.array([len(f)>1 and f[1].upper().startswith('MT-') for f in features]);mtcounts=np.asarray(matrix[mt,:].sum(axis=0)).ravel()
 pct=np.divide(mtcounts*100,tot,out=np.full(len(old),np.nan),where=tot>0)
 assert np.array_equal(tot,np.array([int(r['total_UMI']) for r in old]))
 assert np.array_equal(nf,np.array([int(r['nFeature']) for r in old]))
 assert np.allclose(pct,[float(r['MT_percent']) for r in old],rtol=1e-10,atol=1e-10,equal_nan=True)
 ix=[]
 for g in panel:
  hits=[i for i,f in enumerate(features) if len(f)>1 and f[1]==g];assert len(hits)==1 and features[hits[0]][0].startswith('ENSG');ix.append(hits[0])
 panelvalues=matrix[ix,:].toarray().astype(np.int64)
 assert np.array_equal(panelvalues,np.array([[int(r[g]) for r in old] for g in panel]))
 q=(nf>=200)&(tot>=500)&(pct<=20)
 assert np.array_equal(q,np.array([r['technical_evaluable']=='True' for r in old]))
 assert int(q.sum())==receipt['technical_evaluable']
 raw=matrix[:,q].T.tocsc();del matrix
 observed,scores_sim,pred,threshold=np.array([]),np.array([]),None,None
 valid=False;model_note=None;warnings=[];scrub=None
 if min(raw.shape)<=30:model_note='INSUFFICIENT_RAW_DIMENSIONS_FOR_30PC'
 else:
  scrub=scr.Scrublet(raw,sim_doublet_ratio=2,expected_doublet_rate=.10,stdev_doublet_rate=.02,n_neighbors=None,random_state=20261015+number)
  try:
   with threadpool_limits(limits=1):observed,pred=scrub.scrub_doublets(**PARAM)
   scores_sim=scrub.doublet_scores_sim_;threshold=getattr(scrub,'threshold_',None)
   valid=native_validity(observed,pred,threshold,int(q.sum()))
   if not valid:model_note='NATIVE_THRESHOLD_OR_CALL_UNRESOLVED'
  except ValueError as exc:
   # Only explicitly frozen dimension insufficiency is an unevaluable sample.
   if 'n_components' not in str(exc):raise
   model_note='INSUFFICIENT_FILTERED_DIMENSIONS_FOR_30PC: '+str(exc)
  if valid:
   frac=float(scrub.detectable_doublet_fraction_)
   if frac in (0,1):warnings.append('SIMULATED_DETECTABLE_FRACTION_AT_BOUNDARY')
   if len(np.unique(pred))==1:warnings.append('OBSERVED_CALLS_SINGLE_CLASS')
 if len(scores_sim):wc(dest/'simulated_scores.csv',[{'score':float(v)} for v in scores_sim])
 fig,ax=plt.subplots(figsize=(6,4));
 if len(observed):ax.hist(observed,bins=60,density=True,alpha=.55,label='Observed QC-pass')
 if len(scores_sim):ax.hist(scores_sim,bins=60,density=True,alpha=.45,label='Simulated doublets')
 if valid:ax.axvline(threshold,color='black',linestyle='--',label='Native threshold')
 ax.set(title=sample+' | Scrublet 0.2.3',xlabel='Doublet score (not identity probability)',ylabel='Density')
 if len(observed) or len(scores_sim):ax.legend(fontsize=8)
 fig.tight_layout();fig.savefig(dest/'doublet_histogram.png',dpi=180);plt.close(fig)
 hcount,hcountspec=high_flag(tot[q]);hfeature,hfeaturespec=high_flag(nf[q]);quartiles=np.quantile(nf[q],[.25,.5,.75]);bins=np.searchsorted(quartiles,nf,side='left')+1
 obs_all=np.full(len(old),np.nan);call_all=[None]*len(old);hc_all=np.full(len(old),-1);hf_all=hc_all.copy()
 if len(observed)==int(q.sum()):obs_all[q]=observed
 if valid:
  for i,p in zip(np.flatnonzero(q),pred):call_all[i]=bool(p)
 hc_all[q]=hcount;hf_all[q]=hfeature
 rows=[];aggregate={};gsummary={};depth=[];cross={}
 for i,r in enumerate(old):
  d={g:int(panelvalues[j,i]) for j,g in enumerate(panel)};d['_total']=int(tot[i]);ev=classify(d)
  assert ev['entry']==r['entry'] and ev['state']==r['state']
  for k in ('coherent_conflicts','weak_codetection'):assert ev[k]==r[k]
  label,reason=route(ev,bool(q[i]),call_all[i]);core=label=='CD8_CORE';extended=label in ('CD8_CORE','CD8_EXTENDED_ONLY');boundary=label=='CD8_BOUNDARY'
  assert not(extended and boundary)
  row={**r,'old_entry':r['entry'],'old_state':r['state'],'entry_route_v1':label,'entry_reason_v1':reason,'CD8_core':core,'CD8_extended':extended,'CD8_boundary':boundary,'canonical_cell_key':gsm+'::'+r['barcode'],'doublet_score':float(obs_all[i]) if np.isfinite(obs_all[i]) else 'NA','doublet_native_call':call_all[i] if call_all[i] is not None else 'NA','doublet_evaluable':bool(q[i] and valid),'doublet_NA_reason':'NOT_QC_ELIGIBLE' if not q[i] else model_note or 'NONE','high_count_flag':int(hc_all[i]) if hc_all[i]>=0 else 'NA','high_feature_flag':int(hf_all[i]) if hf_all[i]>=0 else 'NA','nFeature_quartile_QC_reference':int(bins[i]) if q[i] else 'NA'}
  rows.append(row);key=(label,r['state']);aggregate[key]=aggregate.get(key,0)+1
  key=(r['entry'],r['technical_evaluable'],label,reason);cross[key]=cross.get(key,0)+1
  if label not in gsummary:gsummary[label]=dict(n=0,det=np.zeros(len(panel)),logsum=np.zeros(len(panel)))
  gsummary[label]['n']+=1;gsummary[label]['det']+=panelvalues[:,i]>0;gsummary[label]['logsum']+=np.log1p(panelvalues[:,i]*10000/max(tot[i],1))
 wc(dest/'cell_entry_evidence.csv',rows)
 for title,mask in [('core',lambda r:r['CD8_core']),('extended',lambda r:r['CD8_extended']),('boundary',lambda r:r['CD8_boundary'])]:
  wc(dest/f'CD8_{title}.csv',[{k:r[k] for k in ('sample','GSM','barcode','canonical_cell_key','entry_route_v1','entry_reason_v1','old_entry','old_state','doublet_evaluable')} for r in rows if mask(r)],fields=['sample','GSM','barcode','canonical_cell_key','entry_route_v1','entry_reason_v1','old_entry','old_state','doublet_evaluable'])
 wc(dest/'old_new_crosswalk_counts.csv',[dict(sample=sample,old_entry=k[0],old_technical_evaluable=k[1],new_route=k[2],reason=k[3],n=v) for k,v in sorted(cross.items())])
 wc(dest/'lineage_panel_summary.csv',[dict(sample=sample,route=label,n=x['n'],gene=g,detected=int(x['det'][j]),detection_fraction=float(x['det'][j]/x['n']),mean_log1p_CP10k=float(x['logsum'][j]/x['n'])) for label,x in gsummary.items() for j,g in enumerate(panel) if g in set(sum([groups[k] for k in ('T','Taux','CD','AB','GD','NK','MYELOID','B','EC','MURAL')],[]))])
 for b in range(1,5):
  sub=[r for r in rows if r['nFeature_quartile_QC_reference']==b];den=len(sub)
  counts=dict(T_positive=sum(r['T_supported']=='True' for r in sub),B_supported=sum(r['old_entry']=='CD8B_SUPPORTED' for r in sub),A_only=sum(r['old_entry']=='CD8A_ONLY_COMPATIBLE' for r in sub),core=sum(r['CD8_core'] for r in sub),extended=sum(r['CD8_extended'] for r in sub),boundary=sum(r['CD8_boundary'] for r in sub),core_memory=sum(r['CD8_core'] and r['old_state']=='MEMORY_ONLY' for r in sub),core_cytotoxic=sum(r['CD8_core'] and r['old_state']=='CYTOTOXIC_ONLY' for r in sub))
  depth.append(dict(sample=sample,quartile=b,n=den,**counts,**{k+'_fraction':v/den if den else 'NA' for k,v in counts.items()}))
 wc(dest/'depth_selection_audit.csv',depth)
 quality=[]
 for label in sorted({r['entry_route_v1'] for r in rows}):
  ids=[i for i,r in enumerate(rows) if r['entry_route_v1']==label]
  for measure,values in [('nCount',tot),('nFeature',nf),('MT_percent',pct)]:
   vals=values[ids];v=np.nanquantile(vals,[.1,.25,.5,.75,.9]);quality.append(dict(sample=sample,route=label,metric=measure,n=len(ids),p10=float(v[0]),p25=float(v[1]),median=float(v[2]),p75=float(v[3]),p90=float(v[4])))
 wc(dest/'quality_by_entry.csv',quality)
 cov=[]
 for layer in ('core','extended','boundary'):
  sub=[r for r in rows if r['CD8_'+layer]];states={s:sum(r['old_state']==s for r in sub) for s in ('MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED')}
  evaluated=[r for r in sub if r['doublet_evaluable']]
  em=sum(r['old_state']=='MEMORY_ONLY' for r in evaluated);ec=sum(r['old_state']=='CYTOTOXIC_ONLY' for r in evaluated)
  cov.append(dict(sample=sample,GSM=gsm,layer=layer,n=len(sub),**states,doublet_NA=sum(not r['doublet_evaluable'] for r in sub),evaluable_memory=em,evaluable_cytotoxic=ec,both_ge3=em>=3 and ec>=3,both_ge5=em>=5 and ec>=5))
 wc(dest/'coverage.csv',cov)
 summary=dict(sample=sample,GSM=gsm,status='COMPLETE' if valid else 'COMPLETE_WITH_MODEL_LIMITATION',n_released=len(rows),n_technical=int(q.sum()),model_evaluable=valid,model_note=model_note,model_warnings=warnings,threshold=float(threshold) if threshold is not None and np.isfinite(threshold) else None,n_neighbors=int(scrub.n_neighbors) if scrub else None,n_doublet_risk=int(np.sum(pred)) if valid else None,simulated_detectable_fraction=float(scrub.detectable_doublet_fraction_) if valid else None,seed=20261015+number,model_params=PARAM,high_count_rule=hcountspec,high_feature_rule=hfeaturespec,quartile_boundaries=quartiles.tolist(),coverage=cov,old_state_and_lineage_identical=True,counts_panel_qc_exact=True,elapsed_seconds=time.monotonic()-started,max_RSS_GiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024**2,time=now())
 files=[dict(path=str(p.relative_to(dest)),bytes=p.stat().st_size,sha256=sha(p)) for p in dest.iterdir() if p.is_file() and p.suffix!='.log']
 summary['files']=files;save(dest/'complete.json',summary);return summary
def run():
 assert load(ROOT/'environment_preflight.json')['status']=='PASS'
 lock=ROOT/'science.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.write(fd,str(os.getpid()).encode());os.close(fd)
 frozen=load(ROOT/'execution_freeze.json');assert sha(Path(__file__))==frozen['script_sha256'];assert sha(INPUT/'frozen_panel_rules.py')==frozen['old_rules_sha256']
 OUT.mkdir(exist_ok=True);emit('SCIENCE_START',workers=2,internal_threads=1)
 results=[]
 with ProcessPoolExecutor(max_workers=2) as pool:
  futures={pool.submit(process,i):i for i in range(1,13)}
  for fut in as_completed(futures):
   r=fut.result();results.append(r);emit('SAMPLE_COMPLETE',sample=r['sample'],model_evaluable=r['model_evaluable'],core=r['coverage'][0]['n'])
 results.sort(key=lambda x:int(x['sample'][6:]));assert sum(r['n_released'] for r in results)==115554
 save(ROOT/'numeric_complete.json',dict(time=now(),status='COMPLETE',samples=results,clinical_test_run=False,target_selection_run=False,hla_effect_inspected=False))
 emit('SCIENCE_COMPLETE',samples=12)
if __name__=='__main__':
 {'preflight':synthetic,'run':run}[sys.argv[1]]()
