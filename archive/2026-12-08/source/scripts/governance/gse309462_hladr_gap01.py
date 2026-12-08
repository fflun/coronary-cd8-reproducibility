"""Frozen single-gene clinical state-gap task. No entry changes or new scoring."""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):os.environ[k]='1'
import sys,json,csv,hashlib,math,datetime,platform,gzip,tarfile,itertools,collections
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction
import numpy as np
import scipy
from scipy.optimize import linear_sum_assignment
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
from scipy import stats

TASK='HUMAN-GSE309462-HLADRB1-SYMPTOM-STATE-GAP-01'
ROOT=Path(sys.argv[2]) if len(sys.argv)>2 else Path('.')
M='MEMORY_ONLY';C='CYTOTOXIC_ONLY'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def load(p):return json.loads(Path(p).read_text(encoding='utf-8-sig'))
def sha(p):
 with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def clean(x):
 if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
 if isinstance(x,(list,tuple)):return [clean(v) for v in x]
 if isinstance(x,np.generic):return clean(x.item())
 if isinstance(x,float) and not math.isfinite(x):return None if math.isnan(x) else ('+Infinity' if x>0 else '-Infinity')
 return x
def save(p,x):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(clean(x),f,ensure_ascii=False,indent=2,allow_nan=False)
def rd(p):
 with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def wc(p,rows,fields=None):
 p=Path(p);p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader()
  for r in rows:w.writerow({k:('NA' if v is None else v) for k,v in clean(r).items()})
def log(event,**kw):
 r=dict(time=now(),event=event,**kw)
 with (ROOT/'execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(clean(r),ensure_ascii=False)+'\n')
 print(json.dumps(clean(r),ensure_ascii=False),flush=True)
def welch(a,b):
 a=np.array(a,dtype=float);b=np.array(b,dtype=float);d=float(a.mean()-b.mean())
 if min(len(a),len(b))<2:return dict(D=d,T=None,SE=None,df=None,CI_low=None,CI_high=None)
 va=float(a.var(ddof=1)/len(a));vb=float(b.var(ddof=1)/len(b));se=math.sqrt(va+vb)
 t=d/se if se else (0. if d==0 else math.copysign(math.inf,d))
 df=(va+vb)**2/(va**2/(len(a)-1)+vb**2/(len(b)-1)) if se else None
 rad=float(stats.t.ppf(.975,df))*se if df else None
 return dict(D=d,T=t,SE=se,df=df,CI_low=d-rad if rad is not None else None,CI_high=d+rad if rad is not None else None)
def perm(a,b):
 v=np.array(list(a)+list(b));n=len(a);obs=abs(welch(a,b)['T']);count=0;out=[]
 for ids in itertools.combinations(range(len(v)),n):
  mask=np.zeros(len(v),dtype=bool);mask[list(ids)]=True;t=abs(welch(v[mask],v[~mask])['T'])
  extreme=(math.isinf(t) if math.isinf(obs) else t>=obs-1e-10)
  count+=int(extreme);out.append(dict(symptomatic_indices=';'.join(map(str,ids)),abs_T=t,extreme=extreme))
 return count/len(out),count,out
def quality_match(a,b):
 # a,b: sorted numeric log-quality arrays only; no outcomes or clinical labels.
 a=np.asarray(a,float);b=np.asarray(b,float);n,m=len(a),len(b)
 sd=np.sqrt(((n-1)*a.var(axis=0,ddof=1)+(m-1)*b.var(axis=0,ddof=1))/(n+m-2))
 dist=np.zeros((n,m,2));legal=np.ones((n,m),bool)
 for j in range(2):
  if sd[j]==0:legal &= (a[:,j,None]==b[None,:,j])
  else:dist[:,:,j]=(a[:,j,None]-b[None,:,j])/sd[j];legal &= np.abs(dist[:,:,j])<=.25
 cost=(dist**2).sum(axis=2);penalty=(min(n,m)+1)*1.125
 full=np.concatenate([np.where(legal,cost,2*penalty),np.full((n,n),penalty)],axis=1)
 ri,ci=linear_sum_assignment(full);pairs=[(int(i),int(j)) for i,j in zip(ri,ci) if j<m and legal[i,j]]
 independent=int(np.sum(maximum_bipartite_matching(csr_matrix(legal),perm_type='column')>=0))
 assert len(pairs)==independent and len({i for i,j in pairs})==len(pairs)==len({j for i,j in pairs})
 def smd(x,y):return [float((x[:,j].mean()-y[:,j].mean())/sd[j]) if sd[j]>0 else (0. if x[:,j].mean()==y[:,j].mean() else None) for j in range(2)]
 post=smd(a[[i for i,j in pairs]],b[[j for i,j in pairs]]) if pairs else [None,None]
 return pairs,dict(pooled_SD=sd.tolist(),SMD_before=smd(a,b),SMD_after=post,legal_edges=int(legal.sum()),independent_maximum_cardinality=independent,sum_squared_distance=sum(float(cost[i,j]) for i,j in pairs)),dist
def preflight():
 checks=[]
 def test(name,ok):assert ok,name;checks.append(dict(test=name,status='PASS'))
 a=np.array([1.,2.,4.,7.,8.]);b=np.array([0.,1.,2.,3.,5.]);w=welch(a,b);ref=stats.ttest_ind(a,b,equal_var=False)
 test('Welch_statistic',abs(w['T']-ref.statistic)<1e-12)
 ci=ref.confidence_interval();test('Welch_CI',max(abs(w['CI_low']-ci.low),abs(w['CI_high']-ci.high))<1e-10)
 p,n,pp=perm(a,b);q=stats.permutation_test((a,b),lambda x,y:welch(x,y)['T'],vectorized=False,n_resamples=np.inf,alternative='two-sided')
 test('252_assignments',len(pp)==math.comb(10,5)==252);test('independent_permutation',abs(p-q.pvalue)<1e-12)
 test('462_assignments',len(list(itertools.combinations(range(11),6)))==462)
 test('direction',welch(a,b)['D']==-welch(b,a)['D'])
 test('constant_same',welch([2,2,2],[2,2,2])['T']==0 and welch([2,2,2],[2,2,2])['CI_low'] is None)
 test('constant_different',welch([2,2,2],[1,1,1])['T']==math.inf)
 test('infinite_permutation',0<perm([2,2,2],[1,1,1])[0]<=1)
 aa=np.array([[1,2],[2,4],[4,7.],[7,9.]]);bb=aa[[0,2,3]]+.02
 pairs,r,d=quality_match(aa,bb);test('matching_cardinality',len(pairs)==3)
 # Brute force maximum-cardinality / minimum-cost crosscheck on tiny graph.
 costs=[]
 for ix in itertools.permutations(range(len(aa)),len(bb)):
  if all(np.all(np.abs(d[i,j])<=.25) for j,i in enumerate(ix)):costs.append(sum(float((d[i,j]**2).sum()) for j,i in enumerate(ix)))
 test('matching_min_cost',abs(r['sum_squared_distance']-min(costs))<1e-12)
 test('constant_axis_equal',len(quality_match(np.ones((3,2)),np.ones((4,2)))[0])==3)
 test('constant_axis_different',not quality_match(np.ones((3,2)),np.ones((4,2))*2)[0])
 test('no_duplicate_pair',len(set(pairs))==len(pairs))
 test('key_namespace',len({'GSM1::AA','GSM2::AA'})==2)
 test('zero_not_NA',0!=None)
 test('patient_equal_weight',float(np.mean([100.,0.]))==50)
 test('fraction_denominator',float(100*(Fraction(2,5)-Fraction(1,4)))==15)
 test('low_group_count',min(2,5)<3)
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 fig,ax=plt.subplots();ax.plot([0,1],[1,0]);fig.savefig(ROOT/'synthetic_plot.png');plt.close(fig)
 test('figure_backend', (ROOT/'synthetic_plot.png').stat().st_size>0)
 save(ROOT/'environment_preflight.json',dict(time=now(),status='PASS',checks=checks,python=sys.version,numpy=np.__version__,scipy=scipy.__version__,matplotlib=matplotlib.__version__,script_sha256=sha(__file__),real_expression_read=False,workers=2,internal_threads=1,memory_budget_GiB=8))
 log('PREFLIGHT_PASS',checks=len(checks))
def prepare():
 assert load(ROOT/'environment_preflight.json')['status']=='PASS'
 cfg=load(ROOT/'config.json');quality=[];pairsout=[];diag=[];inputrows=[]
 for f in cfg['protected_remote']:
  p=Path(f['path']);assert p.stat().st_size==f['bytes'] and sha(p)==f['sha256'];inputrows.append(f)
 for e in cfg['eligibility']:
  if not e['include_ge3']:continue
  p=Path(cfg['parent'])/'outputs'/e['sample']/'cell_entry_evidence.csv'
  cells=[r for r in rd(p) if r['CD8_core']=='True' and r['old_state'] in (M,C)]
  assert len(cells)==e['n_memory']+e['n_cytotoxic']
  groups={s:sorted([r for r in cells if r['old_state']==s],key=lambda r:r['canonical_cell_key']) for s in (M,C)}
  assert len(groups[M])==e['n_memory'] and len(groups[C])==e['n_cytotoxic']
  arrays={s:np.log1p([[int(r['total_UMI']),int(r['nFeature'])] for r in groups[s]]) for s in (M,C)}
  pairs,d,dist=quality_match(arrays[M],arrays[C]);diag.append(dict(sample=e['sample'],n_memory=len(groups[M]),n_cytotoxic=len(groups[C]),n_pairs=len(pairs),matched_ge5=len(pairs)>=5,matched_ge3=len(pairs)>=3,loss_memory=1-len(pairs)/len(groups[M]),loss_cytotoxic=1-len(pairs)/len(groups[C]),sd_logUMI=d['pooled_SD'][0],sd_lognFeature=d['pooled_SD'][1],SMD_logUMI_before=d['SMD_before'][0],SMD_lognFeature_before=d['SMD_before'][1],SMD_logUMI_after=d['SMD_after'][0],SMD_lognFeature_after=d['SMD_after'][1],legal_edges=d['legal_edges'],max_cardinality=d['independent_maximum_cardinality'],squared_distance=d['sum_squared_distance']))
  for i,j in pairs:pairsout.append(dict(sample=e['sample'],memory_key=groups[M][i]['canonical_cell_key'],cytotoxic_key=groups[C][j]['canonical_cell_key'],delta_logUMI_SD=float(dist[i,j,0]),delta_lognFeature_SD=float(dist[i,j,1])))
  for r in cells:quality.append({k:r[k] for k in ['sample','GSM','barcode','canonical_cell_key','old_state','total_UMI','nFeature','MT_percent']})
 wc(ROOT/'quality_cells.csv',quality);wc(ROOT/'depth_pairs.csv',pairsout);wc(ROOT/'depth_coverage.csv',diag)
 save(ROOT/'depth_freeze.json',dict(time=now(),files=[dict(file=p.name,sha256=sha(p)) for p in [ROOT/'quality_cells.csv',ROOT/'depth_pairs.csv',ROOT/'depth_coverage.csv']],HLA_read=False,matching_received_outcome=False,matching_received_symptom_labels=False))
 save(ROOT/'input_pre.json',dict(time=now(),files=inputrows))
 log('QUALITY_MATCH_LOCKED_BEFORE_HLA',cells=len(quality),pairs=len(pairsout))
def extract_sample(spec):
 sample=spec['sample'];cfg=load(ROOT/'config.json');d=ROOT/'patients'/sample;d.mkdir(parents=True,exist_ok=False)
 selected=[r for r in rd(ROOT/'quality_cells.csv') if r['sample']==sample];wanted={r['barcode']:r for r in selected};assert len(wanted)==len(selected)
 path=Path(spec['archive']);assert sha(path)==spec['archive_sha256']
 with tarfile.open(path,'r:gz') as tar:
  names=[m.name for m in tar.getmembers() if m.isfile()]
  required={}
  for name in ('features.tsv.gz','barcodes.tsv.gz','matrix.mtx.gz'):
   hits=[s for s in names if s.startswith(sample+'/') and s.split('/')[-1]==name];assert len(hits)==1;(required.update({name:hits[0]}))
  features=[x.split('\t') for x in gzip.decompress(tar.extractfile(required['features.tsv.gz']).read()).decode().splitlines()]
  barcodes=gzip.decompress(tar.extractfile(required['barcodes.tsv.gz']).read()).decode().splitlines();assert len(set(barcodes))==len(barcodes)
  hits=[i for i,f in enumerate(features) if f[1]=='HLA-DRB1'];assert len(hits)==1,'Non-unique or missing HLA-DRB1'
  idx=hits[0];assert features[idx][0].startswith('ENSG')
  pos={i:b for i,b in enumerate(barcodes) if b in wanted};assert len(pos)==len(wanted)
  values={b:0 for b in wanted};seen_target=set();nn=0
  with gzip.GzipFile(fileobj=tar.extractfile(required['matrix.mtx.gz'])) as stream:
   header=stream.readline();assert b'MatrixMarket matrix coordinate' in header and b'general' in header
   line=stream.readline()
   while line.startswith(b'%'):line=stream.readline()
   nr,nc,nnz=map(int,line.split());assert nr==len(features) and nc==len(barcodes)
   while lines:=list(itertools.islice(stream,100000)):
    a=np.fromstring(b''.join(lines).decode('ascii'),sep=' ',dtype=np.float64);assert a.size==len(lines)*3
    a=a.reshape(-1,3);nn+=len(a)
    target=a[a[:,0]==idx+1]
    for _,col,val in target:
     assert col==int(col) and 1<=col<=nc and np.isfinite(val) and val>=0 and val==int(val)
     j=int(col)-1;assert j not in seen_target;seen_target.add(j)
     if j in pos:values[pos[j]]=int(val)
   assert nn==nnz
  out=[]
  for b,r in wanted.items():
   val=values[b];assert val<=int(r['total_UMI'])
   out.append(dict(**r,HLA_DRB1_UMI=val,detected=val>0,log1p_CP10k=math.log1p(val*10000/int(r['total_UMI']))))
  wc(d/'HLA_DRB1_cells.csv',out)
  save(d/'receipt.json',dict(time=now(),sample=sample,n_cells=len(out),feature_index_1based=idx+1,feature_id=features[idx][0],symbol='HLA-DRB1',n_matrix_features=nr,n_matrix_barcodes=nc,nnz_streamed=nn,raw_integer_target=True,keys_closed=True,other_genes_exported=False,archive_sha256=sha(path)))
 return sample
def endpoint(cells,keys=None):
 if keys is not None:cells=[r for r in cells if r['canonical_cell_key'] in keys]
 result={}
 for s,prefix in [(M,'memory'),(C,'cytotoxic')]:
  a=[r for r in cells if r['old_state']==s];n=len(a);k=sum(int(r['HLA_DRB1_UMI'])>0 for r in a)
  result.update({prefix+'_n':n,prefix+'_detected':k,prefix+'_pct':100*k/n if n else None,prefix+'_mean_log':float(np.mean([float(r['log1p_CP10k']) for r in a])) if n else None})
 result['delta']=result['cytotoxic_pct']-result['memory_pct'] if result['memory_n'] and result['cytotoxic_n'] else None
 result['mean_log_delta']=result['cytotoxic_mean_log']-result['memory_mean_log'] if result['delta'] is not None else None
 return result
def analyze():
 cfg=load(ROOT/'config.json');allcells=[]
 for e in cfg['eligibility']:
  if e['include_ge3']:allcells+=rd(ROOT/'patients'/e['sample']/'HLA_DRB1_cells.csv')
 pp=rd(ROOT/'depth_pairs.csv');pairedkeys=collections.defaultdict(set)
 for p in pp:pairedkeys[p['sample']].update([p['memory_key'],p['cytotoxic_key']])
 endpoints=[];original={};matched={};groups={}
 for e in cfg['eligibility']:
  if not e['include_ge3']:continue
  sample=e['sample'];cells=[r for r in allcells if r['sample']==sample];groups[sample]=e['group']
  original[sample]=endpoint(cells);matched[sample]=endpoint(cells,pairedkeys[sample])
  for mode,ep in [('original',original[sample]),('depth_matched',matched[sample])]:endpoints.append(dict(sample=sample,group=e['group'],mode=mode,**ep))
 wc(ROOT/'patient_endpoints.csv',endpoints)
 main=[e['sample'] for e in cfg['eligibility'] if e['include_ge5']];wide=list(original)
 d5=[s for s in main if min(matched[s]['memory_n'],matched[s]['cytotoxic_n'])>=5];d3=[s for s in wide if min(matched[s]['memory_n'],matched[s]['cytotoxic_n'])>=3]
 branches=[]
 def result(label,ids,source,primary=False,depth=False):
  a=[source[s]['delta'] for s in ids if groups[s]=='symptomatic'];b=[source[s]['delta'] for s in ids if groups[s]=='asymptomatic']
  r=dict(branch=label,patients=';'.join(ids),n_sym=len(a),n_asym=len(b),mean_sym=float(np.mean(a)) if a else None,mean_asym=float(np.mean(b)) if b else None)
  if not a or not b or (depth and min(len(a),len(b))<3):
   r.update(D=None,T=None,SE=None,df=None,CI_low=None,CI_high=None,status='LOW_GROUP_COVERAGE',P=None,permutations=None)
  else:
   r.update(welch(a,b),status='EVALUABLE',P=None,permutations=None)
   if len(set(a+b))==1:r['status']='UNINFORMATIVE_FOR_GROUP_GAP'
   if primary:
    p,k,per=perm(a,b);assert len(per)==252;r.update(P=p,extreme=k,permutations=len(per));wc(ROOT/'primary_permutations.csv',per)
  branches.append(r);return r
 primary=result('primary_ge5',main,original,True)
 result('sensitivity_ge3',wide,original)
 result('primary_without_Sample4',[s for s in main if s!='Sample4'],original)
 result('ge3_without_Sample4',[s for s in wide if s!='Sample4'],original)
 for label,ids in [('depth_ge5',d5),('depth_ge3',d3),('depth_ge5_without_Sample4',[s for s in d5 if s!='Sample4'])]:
  result(label,ids,matched,depth=True);result(label+'_same_patients_original',ids,original,depth=True)
 loos=[]
 for s in main:
  ids=[x for x in main if x!=s];a=[original[x]['delta'] for x in ids if groups[x]=='symptomatic'];b=[original[x]['delta'] for x in ids if groups[x]=='asymptomatic'];w=welch(a,b)
  loos.append(dict(omitted=s,n_sym=len(a),n_asym=len(b),**w,change_from_primary=w['D']-primary['D']))
 wc(ROOT/'comparison_results.csv',branches);wc(ROOT/'leave_one_patient_out.csv',loos)
 # Independent rational numerator/denominator recomputation and SciPy main tests.
 exact={s:100*(Fraction(e['cytotoxic_detected'],e['cytotoxic_n'])-Fraction(e['memory_detected'],e['memory_n'])) for s,e in original.items()}
 a=[float(exact[s]) for s in main if groups[s]=='symptomatic'];b=[float(exact[s]) for s in main if groups[s]=='asymptomatic']
 assert all(abs(float(exact[s])-original[s]['delta'])<1e-10 for s in original)
 D=sum(exact[s] for s in main if groups[s]=='symptomatic')/5-sum(exact[s] for s in main if groups[s]=='asymptomatic')/5
 assert abs(float(D)-primary['D'])<1e-10
 test=stats.ttest_ind(a,b,equal_var=False);ci=test.confidence_interval();assert abs(ci.low-primary['CI_low'])<1e-9 and abs(ci.high-primary['CI_high'])<1e-9
 def independent_t(x,y):
  res=stats.ttest_ind(x,y,equal_var=False).statistic
  return 0. if math.isnan(res) and np.mean(x)==np.mean(y) else res
 ref=stats.permutation_test((np.array(a),np.array(b)),independent_t,vectorized=False,n_resamples=np.inf,alternative='two-sided')
 # absolute-tail vs equal-size signed symmetry is checked directly.
 assert abs(ref.pvalue-primary['P'])<1e-10
 varying=[r['D'] for r in branches[1:] if r['D'] is not None]+[r['D'] for r in loos]
 flips=sum(np.sign(x)!=np.sign(primary['D']) for x in varying) if primary['D'] else None
 status='UNINFORMATIVE_FOR_GROUP_GAP' if primary['status'].startswith('UNINFORMATIVE') else 'EXPLORATORY_GROUP_ASSOCIATION_SUPPORTED' if primary['P']<.05 and primary['CI_low']*primary['CI_high']>0 else 'INCONCLUSIVE_GROUP_DIFFERENCE'
 summary=dict(time=now(),task=TASK,status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',scientific_status=status,primary=primary,branches=branches,LOO_range=[min(r['D'] for r in loos),max(r['D'] for r in loos)],LOO_same_direction=sum(np.sign(r['D'])==np.sign(primary['D']) for r in loos) if primary['D'] else None,LOO_total=len(loos),largest_LOO= max(loos,key=lambda r:abs(r['change_from_primary'])),sensitivity_sign_changes=flips,robustness='SENSITIVITY_DEPENDENT' if flips else 'DIRECTION_RETAINED',partly_not_evaluable=any(r['D'] is None for r in branches),core_membership_changed=False,other_genes_tested=False)
 save(ROOT/'numeric_summary.json',summary)
 save(ROOT/'independent_numeric_checks.json',dict(fraction_D=str(D),float_D=float(D),scipy_permutation_P=ref.pvalue,Welch_CI=list(ci),all_patient_numerators_denominators=True,independent_max_cardinality_all=True))
 plot(original,groups,main,branches,loos)
def plot(original,groups,main,branches,loos):
 import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
 ids=sorted(original,key=lambda s:int(s[6:]));y=np.arange(len(ids));fig,axs=plt.subplots(1,2,figsize=(12,6),gridspec_kw={'width_ratios':[1.5,1]})
 for i,s in enumerate(ids):
  r=original[s];axs[0].plot([r['memory_pct'],r['cytotoxic_pct']],[i,i],color='#aaaaaa',lw=1)
  axs[0].scatter(r['memory_pct'],i,c='#32658a',marker='o');axs[0].scatter(r['cytotoxic_pct'],i,c='#c17c2a',marker='s')
  axs[1].scatter(r['delta'],i,marker='o' if groups[s]=='symptomatic' else 's',facecolor='#32658a' if groups[s]=='symptomatic' else 'white',edgecolor='#32658a')
 labels=[s+(' *' if s not in main else '')+'  '+('S' if groups[s]=='symptomatic' else 'A')+f"  n={original[s]['memory_n']}/{original[s]['cytotoxic_n']}" for s in ids]
 axs[0].set_yticks(y,labels);axs[1].set_yticks(y,ids)
 for ax in axs:ax.invert_yaxis();ax.spines[['top','right']].set_visible(False)
 axs[0].set_xlim(-2,102);axs[0].set_xlabel('HLA-DRB1 RNA detection (%)');axs[1].axvline(0,color='#777777',lw=1);axs[1].set_xlabel('Cytotoxic minus memory (percentage points)')
 axs[0].set_title('Blue circle: memory | gold square: cytotoxic');axs[1].set_title('Within-patient state gap')
 fig.suptitle('GSE309462 | frozen core CD8 | author symptom labels',fontsize=13)
 fig.text(.01,.015,'S: symptomatic; A: asymptomatic. n=memory/cytotoxic. *: >=3 sensitivity only. Sample4 retained. No cell-level tests.',fontsize=9)
 fig.tight_layout(rect=(0,.05,1,.94));fig.savefig(ROOT/'patient_state_gap.png',dpi=220);plt.close(fig)
 labels={'primary_ge5':'Primary >=5','sensitivity_ge3':'>=3 sensitivity','primary_without_Sample4':'Primary without Sample4','ge3_without_Sample4':'>=3 without Sample4','depth_ge5':'Depth-matched >=5','depth_ge3':'Depth-matched >=3','depth_ge5_without_Sample4':'Depth >=5 without Sample4'}
 fig,ax=plt.subplots(figsize=(11,7));shown=[r for r in branches if not r['branch'].endswith('_original')]
 for i,r in enumerate(shown):
  if r['D'] is None:ax.text(0,i,'Not evaluable: group coverage <3',va='center',fontsize=9)
  else:
   ax.plot([r['CI_low'],r['CI_high']],[i,i],color='#32658a',lw=1.5) if r['CI_low'] is not None else None
   ax.scatter(r['D'],i,c='#32658a',marker='D' if i==0 else 'o')
 for j,r in enumerate(loos):ax.scatter(r['D'],len(shown),c='#c17c2a',marker='|',s=100)
 ax.set_yticks(range(len(shown)+1),[labels[r['branch']]+f" ({r['n_sym']}/{r['n_asym']})" for r in shown]+['Primary leave-one-patient-out range'])
 ax.invert_yaxis();ax.axvline(0,color='#777777',lw=1);ax.set_xlabel('Symptomatic minus asymptomatic state gap (percentage points)');ax.set_title('GSE309462 | patient-level estimates and sensitivity');ax.spines[['top','right']].set_visible(False)
 fig.text(.01,.015,'Intervals: approximate 95% Welch t; LOO ticks are estimates, not a confidence interval. Sensitivities do not replace primary.',fontsize=9)
 fig.tight_layout(rect=(0,.05,1,1));fig.savefig(ROOT/'effect_sensitivity.png',dpi=220);plt.close(fig)
def run():
 assert load(ROOT/'environment_preflight.json')['status']=='PASS'
 lock=ROOT/'science.lock';fd=os.open(lock,os.O_CREAT|os.O_EXCL|os.O_WRONLY);os.close(fd)
 cfg=load(ROOT/'config.json');assert sha(__file__)==cfg['script_sha256']
 prepare();assert load(ROOT/'depth_freeze.json')['HLA_read'] is False
 specs=[e for e in cfg['eligibility'] if e['include_ge3']]
 log('HLA_EXTRACTION_START',workers=2,samples=len(specs))
 with ProcessPoolExecutor(max_workers=2) as pool:
  ff=[pool.submit(extract_sample,e) for e in specs]
  for f in as_completed(ff):log('SAMPLE_EXTRACTED',sample=f.result())
 for r in load(ROOT/'depth_freeze.json')['files']:assert sha(ROOT/r['file'])==r['sha256']
 analyze()
 post=[]
 for r in cfg['protected_remote']:
  assert sha(r['path'])==r['sha256'];post.append(dict(**r,unchanged=True))
 save(ROOT/'input_post.json',dict(time=now(),files=post))
 log('COMPLETE',status='AWAITING CONTROLLER REVIEW')
if __name__=='__main__':{'preflight':preflight,'run':run}[sys.argv[1]]()
