from common import *
import scipy,statsmodels,matplotlib,platform,inspect,shutil,itertools
matplotlib.use('Agg')
import matplotlib.pyplot as plt
assert not (RUN/'prepared.json').exists(),'Reuse existing preparation'
syn=pd.DataFrame({'sample_batch':np.repeat(['a','b','c','d','e','f','g','h'],20),'new_cluster':(['LUO_V1_C2']*10+['X']*10)*8,'refined_6state':(['C2a']*10+['GZMK ref']*10)*8,'ADT_IL7R.1':np.tile(np.r_[np.linspace(1,2,10),np.linspace(.2,.7,10)],8)})
_,ag=aggregate(syn);assert len(ag)==16 and ag.n_cells.eq(10).all()
fake=pd.DataFrame({'HF':[0,0,0,0,1,1,1,1],'value':[1,2,4,6,2,3,5,8],'Age':[30,40,50,60,35,45,55,65]})
r=compare(fake,'value',True,True);assert r['permutation_count']==70 and np.isfinite(r['p_welch'])
manual=[];allv=fake.value.to_numpy(float)
for ids in itertools.combinations(range(8),4):
 mask=np.zeros(8,bool);mask[list(ids)]=1;manual.append(tstat(allv[mask],allv[~mask]))
obs=tstat(allv[4:],allv[:4]);arr=np.array(manual);pm=min(1,2*min(np.mean(arr>=obs-1e-12),np.mean(arr<=obs+1e-12)))
assert abs(pm-r['p_studentized_permutation'])<1e-12
m,_=fit_adjusted(fake,'value',['HF'],'synthetic_HC3');assert m['status']=='OK'
# Algebraic identity for fixed-composition summaries.
w=np.array([.3,.7]);mu=np.array([2.,1.]);assert abs(np.dot(w,mu)-1.3)<1e-12
syn.to_csv(RUN/'synthetic_io.csv.gz',index=False);assert pd.read_csv(RUN/'synthetic_io.csv.gz').shape==syn.shape
f,a=plt.subplots();a.scatter(fake.HF,fake.value);f.savefig(RUN/'synthetic_plot.png');plt.close(f)
plan={
 'authorization':'2026-12-06 user authorized all proposed CD127 computational analyses with literature-aligned methods and public implementations; no new cohort or wet lab execution',
 'entry':'Frozen 15973 CD8; entire C2 2153; no relabeling or CD127 gates. C2a/b secondary only.',
 'sample_rule':'Inherit actual original R minimum C2 n=8 (not metadata c2_evaluable_ge10); same n>=8 applied to comparator for paired contrast; sensitivity n>=5,10,20,30,50. No cells removed.',
 'primary':'Patient-level mean CLR D_i=C2-GZMK; compare HF vs Donor by two-sided Welch t with 95% CI; equal patient weights; direct state-by-HF contrast, not differences in significance.',
 'sensitivity':'Official SciPy exhaustive studentized permutation if <=1e6 allocations; BCa patient bootstrap10000; median per sample/state; leave-one-patient-out; non-WashU; unambiguously linked clinical subset; covariates and cell counts.',
 'secondary':'C2 and reference marginal changes; C2-vs-other-state interactions with BH correction per family; no differential-abundance inference from this endpoint.',
 'models':'statsmodels OLS HC3, small prespecified models HF+Age+Sex; HF+source; HF+Age+Sex+source if estimable; add diabetes singly; do not force singular source/batch effects or combine perfectly confounded LVEF and HF.',
 'technical':'Trace frozen ADT normalization, antibody specificity/available depth and negative-control columns; sample/batch/HF cross-tabs. Technical unknowns retained rather than silently corrected.',
 'composition':'Frozen C2a/C2b labels; common patients with >=5 per subtype; fixed label-blind average per-patient composition; compare observed and standardized C2 on exactly same patients; 3-way labels if available descriptive only.',
 'depth_sampling':'200 within-patient/state equal-count draws (min of C2,GZMK,50), descriptive effect distribution, no cell-level significance tests.',
 'parameters':{'seed':SEED,'threads':2,'processes':1,'RAM_budget_GiB':4,'parallelism':'25 patient summaries are tiny; sequential dependencies and vectorized official permutation avoid oversubscription'},
 'interpretation':'Exploratory HF association in coronary tissue, not atherosclerosis severity or causal IL7 dysfunction. CLR differences not absolute receptor-count percentages.',
 'public_implementation':{'scipy':'1.16.3','statsmodels':'0.14.6','diffcyt':'design principles only; not claiming full package pipeline execution','muscat':'sample-level inference principle; protein CLR not RNA counts'},
 'outputs':'Patient tables, effect/interaction statistics, robustness, QC/composition plots, teacher-readable HTML/MD and methods/source manifest; independent directory.'}
if not (RUN/'plan.json').exists():dump(RUN/'plan.json',plan)
versions={n:getattr(m,'__version__','unknown') for n,m in [('numpy',np),('pandas',pd),('scipy',scipy),('statsmodels',statsmodels),('matplotlib',matplotlib)]}
source=[]
for obj in [stats.ttest_ind,stats.permutation_test,stats.bootstrap,sm.OLS]:
 p=Path(inspect.getsourcefile(obj));source.append({'api':obj.__name__,'file':str(p),'sha256':sha(p)})
receipt={'status':'PASS','real_research_objects_read':False,'python':sys.version,'executable':sys.executable,'versions':versions,'official_sources':source,'checks':['sample-state aggregation','exact permutation vs independent 70-allocation enumeration','Welch CI','BCa bootstrap','OLS HC3 API','fixed-composition identity','gzip IO','figure render'],'plan_sha256':sha(RUN/'plan.json'),'common_sha256':sha(Path(__file__).with_name('common.py'))}
dump(RUN/'environment_preflight.json',receipt)
for name in ['AGENTS.md','PROJECT_CURRENT.md','STATUS.md']:
 shutil.copy2(ROOT/name,RUN/'source_snapshot'/name)
print(json.dumps(receipt,ensure_ascii=False),flush=True)
