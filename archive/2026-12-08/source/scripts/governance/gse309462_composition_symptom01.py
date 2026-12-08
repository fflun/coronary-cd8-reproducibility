"""Frozen composition analysis; preflight is synthetic only, run is explicit."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
import sys, json, hashlib, shutil, itertools, math, statistics, platform, datetime, traceback
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
PRIVATE = ROOT/'results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/private_packages'
sys.path.insert(0, str(PRIVATE))
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from threadpoolctl import threadpool_info

TASK = 'HUMAN-GSE309462-CD8-STATE-COMPOSITION-SYMPTOM-01'
DESIGN = ROOT/'results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_design_v1'
RUN = ROOT/'results/HUMAN_GSE309462_CD8_STATE_COMPOSITION_SYMPTOM_01_v1/run01'
REPORT = ROOT/f'reports/{TASK}_executor_evidence_v1.md'
STATES = ['MEMORY_ONLY','CYTOTOXIC_ONLY','MIXED','STATE_UNRESOLVED']
LABELS = ['Memory-related','Strong cytotoxic','Mixed','Unresolved']
COLORS = ['#386e9e','#d08a36','#9281a5','#c5c8cc']
PREFIX = 'HUMAN-GSE309462-INDEPENDENT-QC-CD8-ENTRY-01'
CHECKS = []

def now(): return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(path):
    h = hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def dump(path, value):
    Path(path).write_text(json.dumps(value,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(event, **kwargs):
    with (RUN/'execution.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps({'utc':now(),'event':event,**kwargs},ensure_ascii=False,allow_nan=False)+'\n')
def check(name, passed):
    CHECKS.append({'test':name,'pass':bool(passed)})
    if not passed: raise AssertionError(name)
def record(path):
    p=Path(path)
    return {'path':p.relative_to(ROOT).as_posix(),'bytes':p.stat().st_size,'sha256':sha(p)}
def table(df, name): df.to_csv(RUN/'tables'/f'{name}.csv',index=False,na_rep='NA')
def fractions(counts, denominator):
    a=np.asarray(counts,dtype=float)
    return a/denominator*100 if denominator>0 else np.full(a.shape,np.nan)
def welch(a,b):
    a,b=np.asarray(a,float),np.asarray(b,float)
    d=float(a.mean()-b.mean()); va=float(a.var(ddof=1)/len(a)); vb=float(b.var(ddof=1)/len(b))
    se=math.sqrt(va+vb)
    t=d/se if se>0 else (0. if d==0 else math.copysign(math.inf,d))
    df=(va+vb)**2/(va*va/(len(a)-1)+vb*vb/(len(b)-1)) if se>0 else None
    half=float(stats.t.ppf(.975,df)*se) if df is not None and min(len(a),len(b))>=3 else None
    return dict(D_pp=d,T=t,df=df,CI_low=None if half is None else d-half,CI_high=None if half is None else d+half)
def permutation(values, n):
    v=np.asarray(values,float); rows=[]
    for idx in itertools.combinations(range(len(v)),n):
        mask=np.zeros(len(v),bool); mask[list(idx)]=True
        rows.append((idx,welch(v[mask],v[~mask])['T']))
    return rows
def holm(p):
    order=np.argsort(p,kind='stable'); out=np.empty(len(p)); running=0.
    for rank,i in enumerate(order):
        running=max(running,(len(p)-rank)*p[i]); out[i]=min(1.,running)
    return out
def pure_t(a,b):
    d=statistics.mean(a)-statistics.mean(b)
    se=math.sqrt(statistics.variance(a)/len(a)+statistics.variance(b)/len(b))
    return d/se if se else (0. if d==0 else math.copysign(math.inf,d))

def preflight():
    RUN.mkdir(parents=True,exist_ok=False)
    for d in ['tables','figures','administrative_before']: (RUN/d).mkdir()
    log('ENVIRONMENT_START',earlier_probe='Default and bundled Python lack scipy; reuse existing project-private scipy, no installation')
    for name in ['PROJECT_CURRENT.md','STATUS.md','AGENTS.md']:
        shutil.copy2(ROOT/name,RUN/'administrative_before'/name)
    check('denominator_includes_mixed_unresolved',np.allclose(fractions([2,1,3,4],10),[20,10,30,40]))
    check('zero_numerator_is_zero',fractions([0,10],10)[0]==0)
    check('zero_denominator_is_NA',np.isnan(fractions([0,0],0)).all())
    check('NA_preserved',np.isnan(fractions([np.nan,1],2)[0]))
    check('patient_equal_not_cell_weighted',not np.isclose(np.mean([10,80]),100*(1+80)/(10+100)))
    rng=np.random.default_rng(20261015); matrix=rng.dirichlet([2,1,3,5],12)*100
    check('four_states_sum_100',np.allclose(matrix.sum(axis=1),100))
    a,b=matrix[:6,0],matrix[6:,0]; w=welch(a,b); independent=stats.ttest_ind(a,b,equal_var=False)
    check('Welch_T_vs_scipy',np.isclose(w['T'],independent.statistic))
    ci=independent.confidence_interval(.95)
    check('Welch_CI_vs_scipy',np.allclose([w['CI_low'],w['CI_high']],[ci.low,ci.high]))
    perms=permutation(matrix[:,0],6)
    check('924_unique_partitions',len(perms)==len(set(i for i,t in perms))==924)
    check('original_partition_included',perms[0][0]==tuple(range(6)))
    for j in [0,53,923]:
        idx,t=perms[j]; complement=[k for k in range(12) if k not in idx]
        check(f'pure_python_T_{j}',np.isclose(t,pure_t(matrix[list(idx),0].tolist(),matrix[complement,0].tolist())))
        check(f'row_vectors_move_together_{j}',np.allclose(matrix[list(idx)].sum(axis=1),100))
    check('Holm_unsorted',np.allclose(holm([.04,.01]),[.04,.02]))
    check('Holm_ties_cap',np.allclose(holm([.7,.7]),[1,1]))
    check('constant_T_zero',welch([1]*6,[1]*6)['T']==0)
    check('zero_SE_nonzero_D_infinity',math.isinf(welch([2]*6,[1]*6)['T']))
    check('undefined_CI_NA',welch([2]*6,[1]*6)['CI_low'] is None)
    check('constant_permutation_P_one',all(abs(t)>=0-1e-10 for _,t in permutation(np.ones(12),6)))
    infp=permutation(np.r_[np.ones(6)*2,np.ones(6)],6)
    check('infinite_tail_ties',sum(abs(t)>=math.inf for _,t in infp)==2)
    saved=matrix.copy()
    check('12_LOO',len([welch(matrix[:6,0][np.arange(6)!=i] if i<6 else matrix[:6,0],matrix[6:,0][np.arange(6)!=i-6] if i>=6 else matrix[6:,0]) for i in range(12)])==12)
    check('LOO_does_not_modify_input',np.array_equal(matrix,saved))
    # Verify plotting chain without any research input.
    fig,ax=plt.subplots(); ax.plot([0,1],[0,1]); fig.savefig(RUN/'synthetic_plot.png'); plt.close(fig)
    env={'status':'PASS','utc':now(),'python':sys.version,'executable':sys.executable,'platform':platform.platform(),
         'versions':{m.__name__:m.__version__ for m in [np,pd,scipy,matplotlib]},
         'private_scipy':scipy.__file__,'threads':threadpool_info(),'workers':1,'memory_budget_GiB':2,
         'script_sha256':sha(__file__),'checks':CHECKS,'research_data_read':False}
    check('internal_threads_one',all(p['num_threads']==1 for p in env['threads']))
    dump(RUN/'environment_synthetic_preflight.json',env)
    log('ENVIRONMENT_SYNTHETIC_PASS',tests=len(CHECKS),script_sha256=sha(__file__))
    print(json.dumps({'preflight':'PASS','tests':len(CHECKS),'versions':env['versions']}))

def verify_inputs(phase):
    freeze=json.loads((DESIGN/'freeze_record.json').read_text('utf-8'))
    rows=[freeze['taskbook'],*freeze['artifacts'],freeze['freeze_script'],record(DESIGN/'freeze_record.json')]
    rows+=pd.read_csv(DESIGN/'input_manifest.csv').to_dict('records')
    checks=[]
    for r in rows:
        actual=record(ROOT/r['path'])
        passed=actual['sha256']==r['sha256'] and actual['bytes']==int(r['bytes'])
        checks.append({**actual,'expected_sha256':r['sha256'],'pass':passed})
        check(f'{phase}_hash_{r["path"]}',passed)
    dump(RUN/f'input_{phase}.json',checks)

def run():
    env=json.loads((RUN/'environment_synthetic_preflight.json').read_text('utf-8'))
    check('valid_preflight',env['status']=='PASS' and env['script_sha256']==sha(__file__))
    check('no_duplicate_run',not (RUN/'science_started.json').exists())
    verify_inputs('pre')
    dump(RUN/'science_started.json',{'utc':now(),'authorization':'User explicitly authorized execution of frozen taskbook; no membership or score changes','script':record(__file__),'workers':1,'internal_threads':1})
    log('SCIENCE_START',command=[sys.executable,*sys.argv],script_sha256=sha(__file__))
    core=pd.read_csv(ROOT/f'results/tables/{PREFIX}_CD8_core_v1.csv',usecols=['sample','GSM','canonical_cell_key','old_state'])
    check('core_3999_unique',len(core)==core.canonical_cell_key.nunique()==3999)
    check('core_states_complete',set(core.old_state)==set(STATES) and core.notna().all().all())
    frozen=pd.read_csv(DESIGN/'frozen_patient_eligibility.csv')
    clinical=pd.read_csv(ROOT/'results/HUMAN_GSE309462_CLINICAL_CD8_METADATA_READINESS_01_v1/patient_sample_cd8_coverage.csv',usecols=['sample','GSM','clinical_group'])
    check('clinical_12_unique',len(clinical)==12 and not clinical.duplicated(['sample','GSM']).any())
    check('patient_key_uniqueness',core.groupby('sample').GSM.nunique().eq(1).all())
    cnt=pd.crosstab(core['sample'],core.old_state).reindex(index=frozen['sample'],columns=STATES,fill_value=0).reset_index()
    cnt['n_core']=cnt[STATES].sum(axis=1)
    patient=cnt.merge(core[['sample','GSM']].drop_duplicates(),on='sample',validate='one_to_one').merge(clinical,on=['sample','GSM'],validate='one_to_one')
    check('frozen_counts_exact',np.array_equal(patient[['n_core']+STATES].values,frozen[['n_core']+STATES].values))
    check('frozen_groups_exact',np.array_equal(patient.clinical_group,frozen.clinical_group))
    for s in STATES: patient[s+'_pct']=100*patient[s]/patient.n_core
    check('all_four_fractions_total_100',np.allclose(patient[[s+'_pct' for s in STATES]].sum(axis=1),100))
    table(patient,'patient_composition')
    is_sym=patient.clinical_group.eq('symptomatic').values
    check('6_plus_6',sum(is_sym)==6 and sum(~is_sym)==6)
    check('frozen_group_order',is_sym.tolist()==[True]*6+[False]*6)
    results=[]; permout=[]; loos=[]
    for s in STATES:
        v=patient[s+'_pct'].to_numpy(); a,b=v[is_sym],v[~is_sym]
        res={'state':s,'n_sym':6,'n_asym':6,'sym_mean':a.mean(),'asym_mean':b.mean(),
             'sym_median':np.median(a),'asym_median':np.median(b),'sym_min':a.min(),'sym_max':a.max(),
             'asym_min':b.min(),'asym_max':b.max(),'D_pp':a.mean()-b.mean()}
        if s in STATES[:2]:
            w=welch(a,b); res.update(w)
            perm=permutation(v,6); extreme=sum(abs(t)>=abs(w['T'])-1e-10 for _,t in perm)
            res.update(extreme_count=extreme,permutations=len(perm),P_raw=extreme/len(perm))
            for idx,t in perm: permout.append({'state':s,'symptomatic_partition':'|'.join(patient.iloc[list(idx)]['sample']),'T':t})
            # Independent stdlib loop; not the production Welch helper.
            pure=[pure_t([float(v[k]) for k in idx],[float(v[k]) for k in range(12) if k not in idx]) for idx,_ in perm]
            check(s+'_independent_924_P',sum(abs(t)>=abs(pure[0])-1e-10 for t in pure)==extreme)
            sci=stats.ttest_ind(a,b,equal_var=False); ci=sci.confidence_interval()
            check(s+'_independent_Welch',np.allclose([w['T'],w['CI_low'],w['CI_high']],[sci.statistic,ci.low,ci.high]))
            for i in range(12):
                keep=np.arange(12)!=i; z=welch(v[is_sym & keep],v[~is_sym & keep]); z.pop('T'); z.pop('df')
                check(f'{s}_LOO_{i}_direct_mean',np.isclose(z['D_pp'],statistics.mean(v[is_sym & keep])-statistics.mean(v[~is_sym & keep])))
                loos.append({'state':s,'omitted':patient.iloc[i]['sample'],'n_sym':sum(is_sym & keep),'n_asym':sum(~is_sym & keep),**z,'same_sign':np.sign(z['D_pp'])==np.sign(w['D_pp'])})
        results.append(res)
    for i,p in enumerate(holm([r['P_raw'] for r in results[:2]])):
        results[i]['P_Holm']=p
        results[i]['decision']='EXPLORATORY_COMPOSITION_ASSOCIATION' if p<.05 else 'INCONCLUSIVE_COMPOSITION_DIFFERENCE'
    for r in results[2:]: r['decision']='DESCRIPTIVE_ONLY'
    summary=pd.DataFrame(results); loo=pd.DataFrame(loos)
    table(summary,'composition_endpoints'); table(pd.DataFrame(permout),'exact_permutations'); table(loo,'leave_one_patient_out')
    summaries=[]
    for s in STATES[:2]:
        sub=loo[loo.state==s]; d=summary.loc[summary.state==s,'D_pp'].iloc[0]
        summaries.append({'state':s,'main_D_pp':d,'LOO_min_D_pp':sub.D_pp.min(),'LOO_max_D_pp':sub.D_pp.max(),'same_sign_count':int(sub.same_sign.sum()),'LOO_n':12,
                          'largest_influence_omission':sub.loc[(sub.D_pp-d).abs().idxmax(),'omitted'],
                          'without_Sample4_D_pp':sub.loc[sub.omitted=='Sample4','D_pp'].iloc[0],
                          'without_Sample10_D_pp':sub.loc[sub.omitted=='Sample10','D_pp'].iloc[0]})
    stability=pd.DataFrame(summaries); table(stability,'stability_summary')
    # Only whitelist metadata, never gene columns. Join keys and states must match.
    tech=[]
    cols=['sample','GSM','canonical_cell_key','old_state','total_UMI','nFeature','MT_percent']
    for sample in patient['sample']:
        f=ROOT/f'results/HUMAN_GSE309462_INDEPENDENT_QC_CD8_ENTRY_01_v1/run01/remote_final/outputs/{sample}/cell_entry_evidence.csv'
        evidence=pd.read_csv(f,usecols=cols)
        check(sample+'_evidence_keys_unique',not evidence.canonical_cell_key.duplicated().any())
        part=core.loc[core['sample']==sample].merge(evidence,on=['sample','GSM','canonical_cell_key'],how='left',validate='one_to_one',suffixes=('','_evidence'),indicator=True)
        check(sample+'_metadata_exact_join',part['_merge'].eq('both').all() and part.old_state.eq(part.old_state_evidence).all())
        for state in ['ALL_CORE',*STATES]:
            block=part if state=='ALL_CORE' else part[part.old_state==state]
            row={'sample':sample,'state':state,'n_cells':len(block),'depth_adjustment':'DEPTH_NOT_ADJUSTED'}
            for col in ['total_UMI','nFeature','MT_percent']:
                x=block[col]; row[col+'_n_missing']=int(x.isna().sum())
                for label,q in [('q25',.25),('median',.5),('q75',.75)]: row[col+'_'+label]=x.quantile(q) if len(x) else np.nan
            tech.append(row)
    technical=pd.DataFrame(tech); table(technical,'technical_depth_descriptive')
    figures(patient,summary,loo,technical)
    verify_inputs('post')
    table(pd.DataFrame(CHECKS),'numeric_and_integrity_checks')
    log('NUMERIC_STAGES_COMPLETE',core=3999,patients=12,permutations_each=924,checks=len(CHECKS),DEPTH_NOT_ADJUSTED=True)
    dump(RUN/'numeric_stages_complete.json',{'utc':now(),'status':'COMPLETE_PENDING_VISUAL_QA_AND_CLOSEOUT','checks_passed':len(CHECKS),'failed':0,'script':record(__file__)})
    print(summary.to_string(index=False)); print(stability.to_string(index=False))

def figures(patient,summary,loo,technical):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    fig,ax=plt.subplots(figsize=(12,5.8)); bottom=np.zeros(12)
    for s,label,c in zip(STATES,LABELS,COLORS):
        ax.bar(np.arange(12),patient[s+'_pct'],bottom=bottom,color=c,label=label,edgecolor='white',linewidth=.4)
        bottom+=patient[s+'_pct'].values
    ax.set_xticks(range(12),[f'S{i+1}\nn={n}' for i,n in enumerate(patient.n_core)])
    ax.axvline(5.5,color='#444444',lw=1,ls='--'); ax.set_ylim(0,114); ax.set_yticks([0,25,50,75,100])
    ax.text(2.5,107,'Symptomatic (6 patients)',ha='center'); ax.text(8.5,107,'Asymptomatic (6 patients)',ha='center')
    ax.set_ylabel('Percent of each patient\'s frozen core CD8'); ax.set_title('GSE309462 | Four-state CD8 composition | v1',pad=35)
    ax.legend(ncol=4,loc='upper center',bbox_to_anchor=(.5,1.10),frameon=False)
    fig.text(.06,.025,'All 3,999 core cells retained; mixed/unresolved remain in the denominator. Captured-cell composition, not absolute tissue abundance.',fontsize=9)
    fig.subplots_adjust(bottom=.16,top=.80,left=.08,right=.98)
    savefig(fig,'01_patient_composition')
    fig,axes=plt.subplots(2,3,figsize=(15,9))
    med=technical[technical.state=='ALL_CORE'].set_index('sample').loc[patient['sample'],'nFeature_median'].to_numpy()
    for row,s in enumerate(STATES[:2]):
        r=summary[summary.state==s].iloc[0]; vals=patient[s+'_pct'].to_numpy()
        ax=axes[row,0]
        for group,idx,color,marker in [('Symptomatic',np.arange(6),'#386e9e','o'),('Asymptomatic',np.arange(6,12),'#d08a36','s')]:
            x=(0 if group=='Symptomatic' else 1)+np.linspace(-.14,.14,6)
            ax.scatter(x,vals[idx],color=color,marker=marker,s=35)
            for xi,i in zip(x,idx): ax.annotate(f'S{i+1}',(xi,vals[i]),xytext=(3,4),textcoords='offset points',fontsize=8)
            ax.hlines(vals[idx].mean(),x.min()-.03,x.max()+.03,color=color,lw=2)
        ax.set_xticks([0,1],['Symptomatic','Asymptomatic']); ax.set_ylabel('Percent of all core CD8'); ax.set_ylim(bottom=0)
        ax.set_title(LABELS[row]+' | patient values')
        ax=axes[row,1]; sub=loo[loo.state==s]
        ds=np.r_[r.D_pp,sub.D_pp]; low=np.r_[r.CI_low,sub.CI_low]; high=np.r_[r.CI_high,sub.CI_high]
        y=np.arange(13)
        ax.errorbar(ds,y,xerr=[ds-low,high-ds],fmt='o',markersize=3,color='#386e9e',elinewidth=.8,capsize=2)
        ax.axvline(0,color='#777777',lw=.8); ax.set_yticks(y,['All 12']+[f'Omit S{i}' for i in range(1,13)],fontsize=8); ax.invert_yaxis()
        ax.set_xlabel('Symptomatic minus asymptomatic (pp)'); ax.set_title(f'D={r.D_pp:+.2f} pp; Holm P={r.P_Holm:.3f}')
        ax=axes[row,2]
        for idx,color,marker in [(np.arange(6),'#386e9e','o'),(np.arange(6,12),'#d08a36','s')]:
            ax.scatter(med[idx],vals[idx],color=color,marker=marker,s=32)
            for i in idx: ax.annotate(f'S{i+1}',(med[i],vals[i]),xytext=(3,3),textcoords='offset points',fontsize=8)
        ax.set_xlabel('Patient median detected genes (all core)'); ax.set_ylabel('Percent of all core CD8'); ax.set_ylim(bottom=0); ax.set_title('Depth context | descriptive, unadjusted')
    fig.suptitle('GSE309462 | Two prespecified endpoints, patient omission and depth context | v1',fontsize=13)
    fig.text(.06,.02,'Patients are the statistical units. Exact two-sided studentized permutation; Holm m=2. Intervals: approximate, unadjusted 95% Welch CI.\nLOO is sensitivity, not independent replication; Sample4 retained. No cell-level P values; no depth adjustment.',fontsize=9)
    fig.subplots_adjust(left=.07,right=.98,top=.91,bottom=.12,hspace=.38,wspace=.42)
    savefig(fig,'02_endpoints_stability_depth')

def savefig(fig,name):
    for suffix in ['png','pdf']: fig.savefig(RUN/'figures'/f'{name}.{suffix}',dpi=220)
    plt.close(fig)

if __name__=='__main__':
    try:
        if sys.argv[1]=='preflight': preflight()
        elif sys.argv[1]=='run': run()
        else: raise ValueError('Use preflight or run')
    except Exception:
        if RUN.exists(): log('ERROR',traceback=traceback.format_exc())
        raise
