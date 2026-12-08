"""Bounded symptom contrast of saved patient deltas; never fits expression models."""
from pathlib import Path
import os, sys, json, csv, hashlib, itertools, math, statistics, datetime, gzip
sys.path.insert(0, str(Path(__file__).resolve().parents[2]/'results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1/environment/packages'))
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
import numpy as np
import scipy
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE253903-C1-SYMPTOM-CONTRAST-01'
OUT = ROOT/'results/HUMAN_GSE253903_C1_SYMPTOM_CONTRAST_01_v1'
LOG = ROOT/'logs'/f'{TASK}.log'
PLAN = ROOT/'reports/tasks'/f'{TASK}_executor_task_v1.md'
T = 'results/tables/'
P = T+'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_'
U = T+'HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_'
W = 'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis/'
INPUTS = {
 'metadata':T+'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv',
 'coverage':'results/HUMAN_GSE253903_CLINICAL_PAIRED_COVERAGE_01_v1/clinical_candidate_reference_coverage.json',
 'coverage_receipt':'results/HUMAN_GSE253903_CLINICAL_PAIRED_COVERAGE_01_v1/output_manifest.json',
 'primary_design':P+'primary_library_design_v1.csv', 'S1_design':P+'S1_library_design_v1.csv',
 'U_design':U+'U_primary_library_design_v1.csv', 'U_denominators':U+'six_patient_denominators_v1.csv',
 'ledger':P+'all_feature_filter_ledger_v1.csv',
 'primary_delta':P+'all_feature_patient_descriptive_delta_v1.csv.gz',
 'primary_delta_crosscheck':W+'primary/patient_paired_logCPM_delta.csv',
 'S1_delta':W+'workers/S1/patient_paired_logCPM_delta.csv',
 'CU6_delta':W+'workers/LOO_5/patient_paired_logCPM_delta.csv',
 'U_delta':U+'U_primary_patient_paired_logCPM_delta_v1.csv',
 'primary_lcpm':W+'primary/descriptive_logCPM.csv',
 'S1_lcpm':W+'workers/S1/descriptive_logCPM.csv',
 'CU6_lcpm':W+'workers/LOO_5/descriptive_logCPM.csv',
 'S1_parameters':W+'workers/S1/parameters_before_fit.json',
 'CU6_parameters':W+'workers/LOO_5/parameters_before_fit.json',
 'primary_manifest':P+'output_manifest_v1.json', 'U_manifest':U+'output_manifest_v1.json',
 'primary_code':'scripts/atlas/HUMAN_GSE253903_patient_function_analysis_v1.R',
 'U_code':'scripts/atlas/HUMAN_GSE253903_C1_reference_composition_analysis_v1.R',
 'common_support':'reports/HUMAN-GSE253903-C1-COMMON-SUPPORT-IDENTIFIABILITY-01_completion_v1.md',
 'taskbook':str(PLAN.relative_to(ROOT)), 'script':str(Path(__file__).resolve().relative_to(ROOT)),
 'STATUS':'STATUS.md', 'current_before':'PROJECT_CURRENT.md'}
GENES = {'CST7':'ENSG00000077984','GZMA':'ENSG00000145649','CCL4':'ENSG00000275302'}
PTS = [f'GSE253903::carotid_{i}' for i in (9,13,15,16,17,18,19)]
SYM = {f'GSE253903::carotid_{i}' for i in (9,13,18)}
PTS6 = [p for p in PTS if not p.endswith('_17')]
CHECKS = []

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p): return hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
def rec(p): return {'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)}
def log(message):
    with LOG.open('a',encoding='utf-8') as f: f.write(now()+' '+message+'\n')
def write(name, value):
    p = OUT/name
    with p.open('x',encoding='utf-8') as f: json.dump(value,f,ensure_ascii=False,indent=2,allow_nan=False)
def ck(name, ok):
    CHECKS.append({'check':name,'pass':bool(ok)})
    if not ok: raise AssertionError(name)
def rows(key):
    p=ROOT/INPUTS[key]
    opener=gzip.open if p.suffix=='.gz' else open
    with opener(p,'rt',encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def selected(key):
    data=rows(key); z={}
    for g,fid in GENES.items():
        q=[r for r in data if r['feature_id']==fid]
        ck(key+':unique:'+g,len(q)==1); z[g]=q[0]
    return z
def welch(x,y):
    x,y=np.asarray(x,float),np.asarray(y,float)
    if min(len(x),len(y))<2 or not(np.isfinite(x).all() and np.isfinite(y).all()):
        raise ValueError('missing/nonfinite/too few patient observations')
    d=float(x.mean()-y.mean()); a=float(x.var(ddof=1)/len(x)); b=float(y.var(ddof=1)/len(y))
    if a+b==0: return d, 0.0 if d==0 else math.copysign(math.inf,d),0.0,math.inf
    se=math.sqrt(a+b); df=(a+b)**2/(a*a/(len(x)-1)+b*b/(len(y)-1))
    return d,d/se,se,df
def exact(x,y):
    d,t,se,df=welch(x,y); allv=np.r_[x,y]; null=[]
    for ix in itertools.combinations(range(len(allv)),len(x)):
        ix=set(ix); a=[v for i,v in enumerate(allv) if i in ix]; b=[v for i,v in enumerate(allv) if i not in ix]
        null.append(welch(a,b)[1])
    tol=1e-12*max(1,abs(t)) if math.isfinite(t) else 0
    extreme=sum(abs(v)>=abs(t)-tol for v in null)
    return d,t,se,df,extreme/len(null),null,extreme
def bh(p):
    p=np.asarray(p,float); ix=np.argsort(p); q=np.empty(len(p))
    q[ix]=np.minimum(1,np.minimum.accumulate((p[ix]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return q.tolist()
def independently(x,y):
    # Standard-library means/variance and bitmask partitions, independent of main helpers.
    def t(a,b):
        return (statistics.mean(a)-statistics.mean(b))/math.sqrt(statistics.variance(a)/len(a)+statistics.variance(b)/len(b))
    allv=list(x)+list(y); observed=t(x,y); n=len(allv)
    null=[t([allv[i] for i in range(n) if mask>>i&1], [allv[i] for i in range(n) if not(mask>>i&1)])
          for mask in range(1<<n) if mask.bit_count()==len(x)]
    return observed,sum(abs(v)>=abs(observed)-1e-12*max(1,abs(observed)) for v in null)/len(null)

def freeze():
    OUT.mkdir(parents=True,exist_ok=True)
    ck('no_existing_freeze',not(OUT/'freeze.json').exists())
    write('freeze.json',{'task':TASK,'time_before_real_endpoint_read':now(),'inputs':{k:rec(ROOT/v) for k,v in INPUTS.items()},
        'endpoints':GENES,'primary_patients':PTS,'symptomatic':sorted(SYM),'U_patients':PTS6,
        'new_models':False,'new_expression_read':False,'workers':1,'internal_threads':1,'memory_budget_gb':1})
    # Administrative snapshot only; no original input overwritten.
    (OUT/'PROJECT_CURRENT.before.md').write_bytes((ROOT/'PROJECT_CURRENT.md').read_bytes())
    log('PLAN_AND_INPUTS_FROZEN before clinical endpoint value read; local single worker; no server')
    print('FROZEN',sha(PLAN))

def preflight():
    ck('freeze_exists',(OUT/'freeze.json').exists())
    x=np.array([2.,3.,4.]); y=np.array([-1.,0.,1.,2.])
    a=exact(x,y)
    ck('35_exact_allocations',len(a[5])==35)
    ck('known_positive_difference',abs(a[0]-2.5)<1e-12)
    ck('scipy_welch_agreement',abs(a[1]-stats.ttest_ind(x,y,equal_var=False).statistic)<1e-12)
    ti,pi=independently(list(x),list(y)); ck('independent_enumeration',abs(pi-a[4])<1e-12 and abs(ti-a[1])<1e-12)
    ck('order_invariance',abs(exact(x[::-1],y[::-1])[4]-a[4])<1e-12)
    ck('label_reverse',abs(exact(y,x)[0]+a[0])<1e-12 and abs(exact(y,x)[4]-a[4])<1e-12)
    ck('constant_same',exact([1,1,1],[1,1,1,1])[4]==1)
    ck('BH_known',np.allclose(bh([.01,.04,.03]),[.03,.04,.04]))
    try: welch([1,float('nan'),3],[1,2,3,4]); bad=False
    except ValueError: bad=True
    ck('missing_not_zero',bad)
    write('environment_preflight.json',{'time':now(),'python':sys.version,'executable':sys.executable,'numpy':np.__version__,'scipy':scipy.__version__,
         'checks':CHECKS,'real_research_values_read':False})
    log('ENVIRONMENT_SYNTHETIC_PREFLIGHT_PASS '+str(len(CHECKS))); print('PREFLIGHT PASS',len(CHECKS))

def run():
    freeze=json.loads((OUT/'freeze.json').read_text(encoding='utf-8'))
    pre=json.loads((OUT/'environment_preflight.json').read_text(encoding='utf-8'))
    ck('environment_preflight_pass',all(r['pass'] for r in pre['checks']))
    for k,r in freeze['inputs'].items(): ck('frozen_input:'+k,rec(ROOT/INPUTS[k])==r)
    manifests=[json.loads((ROOT/INPUTS[k]).read_text(encoding='utf-8-sig')) for k in ('primary_manifest','U_manifest')]
    for key in ('primary_delta','primary_delta_crosscheck','S1_delta','CU6_delta','U_delta','primary_lcpm','S1_lcpm','CU6_lcpm','ledger','primary_design','S1_design','U_design'):
        r=rec(ROOT/INPUTS[key]); matched=[a for m in manifests for a in m['artifacts'] if a['path'].replace('\\','/')==r['path']]
        ck('parent_manifest:'+key,len(matched)>=1 and all(a['bytes']==r['bytes'] and a['sha256']==r['sha256'] for a in matched))
    cov=json.loads((ROOT/INPUTS['coverage']).read_text(encoding='utf-8'))['patients']
    cm={r['patient_unit_id']:r for r in cov}; md=rows('metadata'); mm={r['patient_unit_id']:r for r in md}
    ck('unique_12_patients',len(cm)==len(cov)==len(mm)==len(md)==12)
    ck('frozen_population',sum(r['core'] for r in cov)==2698 and sum(r['AB_all'] for r in cov)==312)
    ck('clinical_groups',all(mm[p]['symptom']==cm[p]['symptom']==('Symptomatic' if p in SYM else 'Asymptomatic') for p in PTS))
    ck('primary_coverage',sum(cm[p]['C1_AB'] for p in PTS)==143 and sum(cm[p]['C1_CU_reference'] for p in PTS)==467)
    ck('U_coverage',sum(cm[p]['C1_AB'] for p in PTS6)==136 and sum(cm[p]['C1_U_reference'] for p in PTS6)==237)
    for key,pts,ca,re in [('primary_design',PTS,'C1_AB','C1_CU_reference'),('S1_design',PTS,'S1_AB','S1_reference'),('U_design',PTS6,'C1_AB','C1_U_reference')]:
        dd=rows(key); ck('design_unique:'+key,len(dd)==2*len(pts) and len({(r['patient_unit_id'],r['candidate_status']) for r in dd})==len(dd))
        ck('design_counts:'+key,all(int(r['n_cells'])==cm[r['patient_unit_id']][ca if r['candidate_status']=='Candidate' else re] for r in dd))
    ledger=selected('ledger')
    ck('nondefinition_fixed_three',all(ledger[g]['submitted_symbol']==g and ledger[g]['primary_nondefinition_family']=='TRUE' and ledger[g]['selection_or_previously_described']=='FALSE' for g in GENES))
    log('REAL_ENDPOINT_READ_START after frozen inputs, metadata, denominators and preflight')
    matrices={}; allrows=[]
    for branch,key,pts in [('primary','primary_delta',PTS),('depth_S1','S1_delta',PTS),('same6_CU','CU6_delta',PTS6),('same6_U','U_delta',PTS6)]:
        sel=selected(key); matrices[branch]={}
        for g,row in sel.items():
            ck('exact_patient_keys:'+branch+':'+g,set(row)-{'feature_id'}==set(pts))
            vals={p:float(row[p]) for p in pts}; ck('finite:'+branch+':'+g,all(math.isfinite(v) for v in vals.values()))
            matrices[branch][g]=vals
            for p,v in vals.items(): allrows.append({'branch':branch,'gene':g,'feature_id':GENES[g],'patient':p.split('::')[1],'symptom':cm[p]['symptom'],'delta_log2CPM_candidate_minus_reference':v})
    cross=selected('primary_delta_crosscheck')
    ck('main_delta_export_same',all(abs(float(cross[g][p])-matrices['primary'][g][p])<1e-10 for g in GENES for p in PTS))
    for branch,key in [('primary','primary_lcpm'),('depth_S1','S1_lcpm'),('same6_CU','CU6_lcpm')]:
        lc=selected(key)
        for g,vals in matrices[branch].items():
            ck('saved_lcpm_difference:'+branch+':'+g,all(abs(float(lc[g][p.split('::')[1]+'__Candidate'])-float(lc[g][p.split('::')[1]+'__Reference'])-v)<1e-10 for p,v in vals.items()))
    results=[]; perms=[]; loos=[]; sens=[]
    for g in GENES:
        vals=matrices['primary'][g]; x=[vals[p] for p in PTS if p in SYM]; y=[vals[p] for p in PTS if p not in SYM]
        d,t,se,df,pv,null,n_ext=exact(x,y)
        ck('nondegenerate_observed:'+g,se>0 and all(math.isfinite(z) for z in (d,t,se,df)))
        checkt,checkp=independently(x,y)
        ck('independent_bitmask:'+g,abs(t-checkt)<1e-10 and abs(pv-checkp)<1e-12)
        sr=stats.ttest_ind(x,y,equal_var=False); ci=sr.confidence_interval()
        q=stats.t.ppf(.975,df); low=d-q*se; high=d+q*se
        ck('independent_Welch_CI:'+g,np.allclose([t,low,high],[sr.statistic,ci.low,ci.high],rtol=1e-10,atol=1e-10))
        sp=stats.permutation_test((np.array(x),np.array(y)),lambda a,b:abs(stats.ttest_ind(a,b,equal_var=False).statistic),n_resamples=np.inf,alternative='greater',vectorized=False)
        ck('scipy_absolute_tail:'+g,abs(sp.pvalue-pv)<1e-12 and len(sp.null_distribution)==35)
        results.append({'gene':g,'feature_id':GENES[g],'n_symptomatic':3,'n_asymptomatic':4,
            'mean_symptomatic_delta':float(np.mean(x)),'mean_asymptomatic_delta':float(np.mean(y)),
            'symptomatic_min':min(x),'symptomatic_max':max(x),'asymptomatic_min':min(y),'asymptomatic_max':max(y),
            'difference_symptomatic_minus_asymptomatic':d,'welch_t':t,'welch_df':df,'approx_CI95_low':low,'approx_CI95_high':high,
            'exact_absolute_tail_P':pv,'extreme_allocations':n_ext,'all_allocations':35})
        sx=[p for p in PTS if p in SYM]+[p for p in PTS if p not in SYM]
        for ix,nt in zip(itertools.combinations(range(7),3),null): perms.append({'gene':g,'symptomatic_assignment':[sx[i] for i in ix],'T':nt})
        for omit in PTS:
            pts=[p for p in PTS if p!=omit]; dx=float(np.mean([vals[p] for p in pts if p in SYM])-np.mean([vals[p] for p in pts if p not in SYM]))
            loos.append({'gene':g,'omitted_patient':omit,'difference':dx,'same_direction':bool(np.sign(dx)==np.sign(d)),'change_from_primary':dx-d})
        for branch in ('depth_S1','same6_CU','same6_U'):
            z=matrices[branch][g]; pts=list(z); dx=float(np.mean([z[p] for p in pts if p in SYM])-np.mean([z[p] for p in pts if p not in SYM]))
            sens.append({'gene':g,'branch':branch,'n_symptomatic':sum(p in SYM for p in pts),'n_asymptomatic':sum(p not in SYM for p in pts),
               'difference':dx,'same_direction_as_primary':bool(np.sign(dx)==np.sign(d)),'P':None,'P_reason':'DESCRIPTIVE_SENSITIVITY_NOT_NEW_TEST_FAMILY'})
    qs=bh([r['exact_absolute_tail_P'] for r in results])
    ck('BH_scipy',np.allclose(qs,stats.false_discovery_control([r['exact_absolute_tail_P'] for r in results],method='bh')))
    for r,q in zip(results,qs):
        r['BH_q_three_endpoints']=q; lo=[l for l in loos if l['gene']==r['gene']]
        r.update(LOO_same_direction=sum(z['same_direction'] for z in lo),LOO_min=min(z['difference'] for z in lo),LOO_max=max(z['difference'] for z in lo),
                 most_influential_patient=max(lo,key=lambda z:abs(z['change_from_primary']))['omitted_patient'])
    write('patient_coverage.json',[cm[p] for p in PTS]); write('patient_deltas.json',allrows)
    write('primary_results.json',results); write('all_permutations.json',perms); write('leave_one_patient_out.json',loos); write('sensitivity_results.json',sens)
    post={k:rec(ROOT/v) for k,v in INPUTS.items()}
    ck('all_inputs_pre_post_same',post==freeze['inputs'])
    write('input_post_integrity.json',post); write('checks.json',CHECKS)
    write('numeric_completion.json',{'task':TASK,'time':now(),'status':'EXPLORATION_COMPLETE_AWAITING_INTERPRETATION','tests':3,'preflight_checks':len(pre['checks']),'checks':len(CHECKS),
          'new_expression_read':False,'DE_refit':False,'candidate_changed':False,'U_depth_model':'NA_NOT_RUN_EXISTING_COVERAGE_INSUFFICIENT','models_restarted':False})
    log('NUMERIC_COMPLETE; all inputs unchanged; three primary tests only; no models or downstream started')
    print(json.dumps({'primary':results,'sensitivity':sens,'checks':len(CHECKS)},ensure_ascii=False,indent=2))

if __name__=='__main__':
    try: {'freeze':freeze,'preflight':preflight,'run':run}[sys.argv[1]]()
    except Exception as e:
        log('ERROR '+type(e).__name__+' '+str(e)); raise
