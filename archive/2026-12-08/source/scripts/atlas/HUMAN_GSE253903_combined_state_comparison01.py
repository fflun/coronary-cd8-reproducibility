"""Frozen bounded descriptive comparison. No RDS, refitting, selection, or inference tests."""
from __future__ import annotations
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[key] = '1'
import argparse, hashlib, json, sys, traceback, shutil, statistics, math
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE253903-COMBINED-STATE-COMPARISON-01'
OLD = 'HUMAN-GSE253903-CD8-ENTRY-STATE-01_'
TAB, FIG = ROOT/'results/tables', ROOT/'results/figures'
RUN = ROOT/'results/HUMAN_GSE253903_COMBINED_STATE_COMPARISON_01_v1/run01'
FREEZE = ROOT/'reports/tasks'/f'{TASK}_freeze_v1.json'
LOG = RUN/'execution.log'
FIELDS = {'memory':'score_memory_progenitor_associated','effector':'score_effector_memory',
          'cytotoxic':'score_cytotoxic','HLAII':'score_HLAII_context','IEG':'score_IEG_context'}
NEW = {'HLAII':['HLA-DRA','HLA-DRB1','CD74'],'IEG':['FOS','JUN','JUNB']}
METRICS = list(FIELDS) + ['MEH_fraction','TCF7_EH_fraction']
LABELS = ['Memory','GZMK effector','Cytotoxic','HLA-II','Immediate-early']
LINEAGE = 'CD3D CD3E CD3G TRAC TRBC1 TRBC2 CD8A CD8B TRDC TRGC1 TRGC2 TRDV1 TRDV2 TRDV3 TRGV9 LST1 LYZ TYROBP FCER1G MS4A1 CD79A CD79B COL1A1 COL1A2 DCN LUM VWF PECAM1 EMCN KDR'.split()
MARKERS = list(dict.fromkeys('TCF7 LEF1 IL7R GZMK HLA-DRA HLA-DRB1 CD74 FOS JUN JUNB'.split()+LINEAGE))
CHECKS=[]

def now(): return datetime.now(timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def write_json(p,d):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists(): raise FileExistsError(p)
    p.write_text(json.dumps(d,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def log(s):
    RUN.mkdir(parents=True,exist_ok=True)
    with LOG.open('a',encoding='utf-8') as f: f.write(now()+' '+s+'\n')
    print(s,flush=True)
def check(name,ok,detail=''):
    CHECKS.append(dict(check=name,passed=bool(ok),detail=str(detail)))
    if not ok: raise RuntimeError(name+': '+str(detail))
def save(df,name):
    p=TAB/f'{TASK}_{name}.csv'
    if p.exists(): raise FileExistsError(p)
    df.to_csv(p,index=False,na_rep='NA',float_format='%.15g')
    return p
def read(name): return pd.read_csv(TAB/f'{TASK}_{name}.csv')
def med(x):
    a=np.asarray(x,dtype=float); a=a[np.isfinite(a)]
    return float(np.median(a)) if len(a) else np.nan
def q(x,p): return float(np.quantile(np.asarray(x,float),p,method='linear'))
def overlap(a,b):
    bounds={k:(max(q(a[k],.1),q(b[k],.1)),min(q(a[k],.9),q(b[k],.9))) for k in ['nCount','nFeature']}
    ma=pd.Series(True,index=a.index); mb=pd.Series(True,index=b.index)
    for k,(lo,hi) in bounds.items():
        ma &= a[k].between(lo,hi,inclusive='both'); mb &= b[k].between(lo,hi,inclusive='both')
    return ma,mb,bounds
def point(d,metric):
    if metric in FIELDS: return med(d[FIELDS[metric]])
    col='MEH' if metric=='MEH_fraction' else 'TCF7_EH'
    if not len(d) or d[col].isna().any(): return np.nan
    return float(d[col].sum()/len(d))
def preflight():
    if (RUN/'environment_receipt.json').exists(): raise RuntimeError('Environment receipt exists: inspect instead of repeat')
    RUN.mkdir(parents=True,exist_ok=True)
    log('Authorization: user explicitly authorized execution of frozen design_v1; no scope change.')
    log('Prior diagnostic only: bundled Python lacked matplotlib; reuse existing Python312 with exact prior numpy/pandas/matplotlib versions. No installation/upgrade.')
    log('Prior file discovery rg shell wildcard rejected; corrected to directory -g filters. No scientific inputs affected.')
    for name in ['PROJECT_CURRENT.md','STATUS.md']:
        shutil.copy2(ROOT/name,RUN/('pre_'+name))
    versions={m.__name__:m.__version__ for m in [np,pd,matplotlib]}
    t=np.array([0.,2.,4.]); z=(t-t.mean())/t.std(ddof=1)
    check('synthetic_z_ddof1',np.allclose(z,[-1,0,1]))
    check('synthetic_type7',q([0,10],.1)==1)
    a=pd.DataFrame({'nCount':[0,2,4,6,8],'nFeature':[0,2,4,6,8]})
    b=pd.DataFrame({'nCount':[2,4,6,8,10],'nFeature':[2,4,6,8,10]})
    ma,mb,bo=overlap(a,b)
    check('synthetic_intersection',a.index[ma].tolist()==[2,3] and b.index[mb].tolist()==[1,2])
    check('synthetic_empty_range',not overlap(a,b+100)[0].any())
    check('synthetic_patient_equal_weight',med([1,5,9])==5)
    check('synthetic_LOO', [med(np.delete([1,5,9],i)) for i in range(3)]==[7,5,3])
    m=pd.Series([True,False,True]); e=pd.Series([True,True,False]); h=pd.Series([True,True,True])
    check('synthetic_codetection',int((m&e&h).sum())==1)
    check('synthetic_zero_vs_NA',np.isnan(med([np.nan])) and med([0])==0)
    p=pd.DataFrame({'key':['b','a'],'x':[1,2]}).set_index('key').loc[['a','b']]
    check('synthetic_exact_key_order',p.x.tolist()==[2,1])
    try: pd.DataFrame({'key':['a']}).merge(pd.DataFrame({'key':['a','a']}),on='key',validate='one_to_one')
    except pd.errors.MergeError: check('synthetic_duplicate_reject',True)
    else: check('synthetic_duplicate_reject',False)
    fig,ax=plt.subplots(figsize=(3,2)); ax.plot([0,1],[0,1]); fig.savefig(RUN/'synthetic_environment.png'); plt.close(fig)
    check('synthetic_plot', (RUN/'synthetic_environment.png').stat().st_size>1000)
    write_json(RUN/'environment_receipt.json',dict(status='ENVIRONMENT_AND_SYNTHETIC_PASS',at=now(),python=sys.executable,python_version=sys.version,versions=versions,script_sha256=sha(__file__),science_read=False,threads=1,soft_memory_gb=2,server_operations=0,checks=CHECKS))
    log('ENVIRONMENT + SYNTHETIC PASS; real scientific data not read.')

def mainrun():
    env=json.loads((RUN/'environment_receipt.json').read_text(encoding='utf-8'))
    check('preflight_script_identity',env['script_sha256']==sha(__file__))
    if (RUN/'numeric_complete.json').exists(): raise RuntimeError('Numeric complete; do not rerun')
    check('no_prior_science_output',not (TAB/f'{TASK}_cell_sidecar.csv').exists())
    freeze=json.loads(FREEZE.read_text(encoding='utf-8')); hashes=[]
    for a in freeze['artifacts']:
        p=ROOT/a['path']; same=p.exists() and p.stat().st_size==a['bytes'] and sha(p)==a['sha256']
        check('pre_hash_'+p.name,same)
        hashes.append({**a,'pre_match':same})
    save(pd.DataFrame(hashes),'input_integrity_pre')
    log('19/19 frozen artifacts PASS; begin bounded exact-export numeric work.')
    core=pd.read_csv(TAB/(OLD+'CD8_core_reviewed_v1.csv'),keep_default_na=False)
    ann=pd.read_csv(TAB/(OLD+'PhaseB_cell_annotations_reviewed_v1.csv'),keep_default_na=False)
    scores=pd.read_csv(TAB/(OLD+'PhaseCD_core_cell_scores_and_layers.csv.gz'))
    expr=pd.read_csv(TAB/(OLD+'PhaseB_extended_canonical_cell_evidence.csv.gz'))
    mp=pd.read_csv(TAB/'HUMAN-GSE253903-PATIENT-METADATA-REVIEW-01_patient_mapping_reviewed_v1.csv',keep_default_na=False)
    for name,d in [('core',core),('ann',ann),('scores',scores),('expr',expr)]:
        check('unique_'+name,d.cell_key.is_unique)
    keys=core.cell_key.tolist()
    check('core_2698',len(core)==2698)
    check('annotation_score_keys',set(keys)==set(ann.cell_key)==set(scores.cell_key))
    check('expression_zero_loss',set(keys).issubset(set(expr.cell_key)))
    check('patient_bridge',len(mp)==12 and mp.gsm.is_unique and mp.patient_unit_id.is_unique)
    ann=ann.set_index('cell_key').loc[keys]; scores=scores.set_index('cell_key').loc[keys]; expr=expr.set_index('cell_key').loc[keys]
    check('sample_key_agreement',(ann.gsm.values==scores.gsm.values).all() and (ann.gsm.values==expr.gsm.values).all())
    check('cluster_score_agreement',(ann.cluster.values==scores.cluster.values).all())
    check('cluster_counts',ann.cluster.value_counts().sort_index().tolist()==[946,708,404,303,241,76,20])
    check('A90_B222',int((scores.exploratory_layer=='A_strong_pattern_candidate').sum())==90 and int((scores.exploratory_layer=='B_intermediate_pattern_candidate').sum())==222)
    coverage=pd.read_csv(TAB/(OLD+'PhaseCD_program_feature_coverage.csv'))
    old_genes=set(';'.join(coverage.genes).split(';'))
    check('original_25_gene_columns',len(old_genes)==25 and all('count_'+g in expr and 'existing_logdata_'+g in expr for g in old_genes))
    df=ann[['gsm','cluster','base_working_state','overlay','decision','biological_identity_limit']].copy()
    df['patient']=df.gsm.map(mp.set_index('gsm').author_sample_id)
    df['patient_unit_id']=df.gsm.map(mp.set_index('gsm').patient_unit_id)
    check('patient_bridge_complete',df.patient.notna().all())
    for col in ['nCount','nFeature','percent_mt','scrublet_score','exploratory_layer']+list(FIELDS.values())[:3]: df[col]=scores[col]
    for col in ['nCount','nFeature']:
        check('valid_'+col,np.isfinite(df[col]).all() and (df[col]>=0).all())
    for col in list(FIELDS.values())[:3]: check('original_score_exact_'+col,np.array_equal(df[col].values,scores[col].values))
    core_flags=core.set_index('cell_key').loc[keys]
    for col in ['reviewed_decision','reviewed_reason','exclusive_tier']: df['entry_'+col]=core_flags[col]
    baselines=[]
    for axis,genes in NEW.items():
        zz=[]; valid=True
        for gene in genes:
            col='existing_logdata_'+gene
            v=expr[col].to_numpy(float) if col in expr else np.full(len(df),np.nan)
            mu=float(np.mean(v)); sd=float(np.std(v,ddof=1)); ok=np.isfinite(v).all() and np.isfinite(sd) and sd>0
            baselines.append(dict(axis=axis,gene=gene,n=len(v),mean=mu,sd_ddof1=sd,status='EVALUABLE' if ok else 'NA_MISSING_OR_CONSTANT'))
            valid &= ok
            if ok: zz.append((v-mu)/sd)
        df[FIELDS[axis]]=np.mean(zz,axis=0) if valid else np.nan
    for gene in MARKERS:
        col='count_'+gene; df[col]=expr[col] if col in expr else np.nan
        if col in expr: check('nonnegative_counts_'+gene,expr[col].notna().all() and (expr[col]>=0).all() and (expr[col]%1==0).all())
    def detected(g):
        v=df['count_'+g]; return v.gt(0).astype('boolean').mask(v.isna(),pd.NA)
    df['M']=detected('TCF7')|detected('LEF1')|detected('IL7R')
    df['E']=detected('GZMK')
    hh=pd.concat([detected(g) for g in NEW['HLAII']],axis=1)
    df['H']=hh.sum(axis=1).ge(2).astype('boolean').mask(hh.isna().any(axis=1),pd.NA)
    for name,x in {'ME':df.M&df.E,'MH':df.M&df.H,'EH':df.E&df.H,'MEH':df.M&df.E&df.H,'TCF7_EH':detected('TCF7')&df.E&df.H}.items(): df[name]=x
    check('frozen_order_retained',df.index.tolist()==keys)
    save(pd.DataFrame(baselines),'new_axis_baseline')
    save(df.reset_index(),'cell_sidecar')
    patients=mp.author_sample_id.tolist(); groups={}
    cov=[]; prog=[]; genes=[]; combo=[]; depth=[]; composition=[]
    for pt in patients:
        for cl in range(7):
            d=df[(df.patient==pt)&(df.cluster==cl)]; groups[pt,cl]=d; n=len(d)
            cov.append(dict(patient=pt,cluster=cl,n=n,role='BOUNDARY_ONLY' if cl==6 else 'FROZEN_STATE',source_share=n/int((df.cluster==cl).sum())))
            for metric in METRICS: prog.append(dict(patient=pt,cluster=cl,n=n,metric=metric,value=point(d,metric)))
            for marker in MARKERS:
                for scope,sub in [('all_group',d),('MEH_only',d[d.MEH.fillna(False)])]:
                    v=sub['count_'+marker]; measured=int(v.notna().sum()); nd=int(v.gt(0).sum())
                    genes.append(dict(patient=pt,cluster=cl,scope=scope,gene=marker,N=len(sub),n_measured=measured,n_detected=nd,fraction=nd/len(sub) if len(sub) and measured==len(sub) else np.nan))
            cr=dict(patient=pt,cluster=cl,N=n)
            for flag in ['M','E','H','ME','MH','EH','MEH','TCF7_EH']:
                v=d[flag]; cr[flag+'_n']=int(v.sum()) if not v.isna().any() else np.nan
                cr[flag+'_fraction']=float(v.sum()/n) if n and not v.isna().any() else np.nan
            combo.append(cr)
            sub=d[d.MEH.fillna(False)]
            for bits in range(8):
                mask=pd.Series(True,index=sub.index)
                for j,gene in enumerate(['TCF7','LEF1','IL7R']): mask &= sub['count_'+gene].gt(0)==bool(bits&(1<<j))
                composition.append(dict(patient=pt,cluster=cl,TCF7=int(bool(bits&1)),LEF1=int(bool(bits&2)),IL7R=int(bool(bits&4)),n=int(mask.sum()),MEH_N=len(sub),fraction_within_MEH=int(mask.sum())/len(sub) if len(sub) else np.nan))
            for v in ['nCount','nFeature']:
                depth.append(dict(patient=pt,cluster=cl,metric=v,n=n,**{name:q(d[v],f) if n else np.nan for name,f in [('q10',.1),('q25',.25),('median',.5),('q75',.75),('q90',.9)]}))
    save(pd.DataFrame(cov),'patient_state_coverage'); save(pd.DataFrame(prog),'patient_state_values')
    save(pd.DataFrame(genes),'lineage_and_marker_evidence'); save(pd.DataFrame(combo),'codetection_by_patient_state')
    save(pd.DataFrame(composition),'MEH_marker_composition'); save(pd.DataFrame(depth),'depth_by_patient_state')
    pooled=[]
    for cl in range(7):
        d=df[df.cluster==cl]
        for metric in METRICS: pooled.append(dict(cluster=cl,n=len(d),metric=metric,pooled_value=point(d,metric),interpretation='CELL_WEIGHTED_CONTEXT_NOT_PATIENT_INFERENCE'))
    save(pd.DataFrame(pooled),'pooled_state_context')
    pairs=[]; elig=[]; dr=[]; drkeys=[]
    for pt in patients:
        a=groups[pt,3]
        for ref in [1,0,4]:
            b=groups[pt,ref]; nA,nB=len(a),len(b); ok5=min(nA,nB)>=5; ok3=min(nA,nB)>=3
            er=dict(patient=pt,reference=ref,n_C3=nA,n_reference=nB,eligible5=ok5,eligible3=ok3,reason='EVALUABLE_MAIN' if ok5 else ('SENSITIVITY_ONLY' if ok3 else 'LOW_COVERAGE'))
            elig.append(er)
            rr={**er,'depth_status':'NOT_ELIGIBLE_MAIN','C3_retained':np.nan,'reference_retained':np.nan}
            asub,bsub=a.iloc[:0],b.iloc[:0]; okd=False
            if ok5:
                ma,mb,bounds=overlap(a,b); asub,bsub=a[ma],b[mb]
                rr.update(C3_retained=len(asub),reference_retained=len(bsub))
                for col,(lo,hi) in bounds.items(): rr[col+'_lower']=lo; rr[col+'_upper']=hi
                okd=min(len(asub),len(bsub))>=3
                rr['depth_status']='EVALUABLE' if okd else 'NA_LOW_RETAINED_OR_NO_OVERLAP'
                for role,sub in [('C3',asub),('reference',bsub)]:
                    for key in sub.index: drkeys.append(dict(patient=pt,reference=ref,role=role,cell_key=key,depth_pair_evaluable=okd))
            for col in ['nCount','nFeature']:
                rr['log1p_'+col+'_median_delta']=med(np.log1p(a[col]))-med(np.log1p(b[col])) if nA and nB else np.nan
            dr.append(rr)
            for metric in METRICS:
                va,vb=point(a,metric),point(b,metric)
                pairs.append({**er,'metric':metric,'C3_value':va,'reference_value':vb,'delta':va-vb if nA and nB else np.nan,
                    'depth_evaluable':okd,'depth_C3_value':point(asub,metric) if okd else np.nan,
                    'depth_reference_value':point(bsub,metric) if okd else np.nan,
                    'depth_delta':point(asub,metric)-point(bsub,metric) if okd else np.nan})
    pairs=pd.DataFrame(pairs); save(pairs,'paired_differences');save(pd.DataFrame(elig),'eligibility');save(pd.DataFrame(dr),'depth_overlap_retention');save(pd.DataFrame(drkeys),'depth_membership_audit')
    summaries=[]; loos=[]
    for ref in [1,0,4]:
        for metric in METRICS:
            p=pairs[(pairs.reference==ref)&(pairs.metric==metric)]
            for scope,mask,col in [('primary5',p.eligible5,'delta'),('sensitivity3',p.eligible3,'delta'),('depth_same_patients_full',p.eligible5&p.depth_evaluable,'delta'),('depth_subset',p.eligible5&p.depth_evaluable,'depth_delta')]:
                d=p[mask]; vals=d[col].dropna().to_numpy(float)
                summaries.append(dict(reference=ref,metric=metric,scope=scope,n_eligible=len(d),n_evaluable=len(vals),median_delta=med(vals),q25=q(vals,.25) if len(vals) else np.nan,q75=q(vals,.75) if len(vals) else np.nan,positive=int((vals>0).sum()),negative=int((vals<0).sum()),zero=int((vals==0).sum()),patients=';'.join(d.loc[d[col].notna(),'patient'])))
            main=p[p.eligible5 & p.delta.notna()]; orig=med(main.delta)
            for pt in main.patient:
                vals=main.loc[main.patient!=pt,'delta']; val=med(vals)
                loos.append(dict(reference=ref,metric=metric,omitted_patient=pt,n_remaining=len(vals),median_delta=val,original_median=orig,sign_same=bool(np.sign(val)==np.sign(orig)),evaluable_for_stability=len(vals)>=2,focus_omission=pt=='carotid_6' or (ref==4 and pt=='carotid_13')))
    summaries=pd.DataFrame(summaries); loos=pd.DataFrame(loos)
    save(summaries,'effect_summary');save(loos,'leave_one_patient_out')
    stable=[]
    for ref in [1,0,4]:
        for metric in METRICS:
            s=summaries[(summaries.reference==ref)&(summaries.metric==metric)].set_index('scope'); l=loos[(loos.reference==ref)&(loos.metric==metric)]
            base=s.loc['primary5','median_delta']; sign=np.sign(base)
            complete=all(s.loc[k,'n_evaluable']>=2 for k in ['primary5','sensitivity3','depth_subset']) and len(l)>0 and l.evaluable_for_stability.all() and np.isfinite(base) and base!=0
            same=complete and np.sign(s.loc['sensitivity3','median_delta'])==sign and np.sign(s.loc['depth_subset','median_delta'])==sign and l.sign_same.all()
            stable.append(dict(reference=ref,metric=metric,primary_median=base,primary_N=s.loc['primary5','n_evaluable'],primary_positive=s.loc['primary5','positive'],primary_negative=s.loc['primary5','negative'],sensitivity3_median=s.loc['sensitivity3','median_delta'],depth_same_patients_full=s.loc['depth_same_patients_full','median_delta'],depth_median=s.loc['depth_subset','median_delta'],depth_N=s.loc['depth_subset','n_evaluable'],LOO_min=l.median_delta.min(),LOO_max=l.median_delta.max(),LOO_direction_changed=int((~l.sign_same).sum()),LOO_N=len(l),status='DIRECTION_MAINTAINED_ALL_EVALUABLE_CHECKS' if same else ('SENSITIVITY_DEPENDENT' if complete else 'INSUFFICIENT_SENSITIVITY_COVERAGE')))
    save(pd.DataFrame(stable),'direction_stability')
    # Independent standard-library verification of primary/LOO aggregation and new z axes.
    for axis,gs in NEW.items():
        if df[FIELDS[axis]].isna().all(): continue
        refs=[]
        for g in gs:
            x=expr['existing_logdata_'+g].tolist(); mu=statistics.mean(x); sd=statistics.stdev(x)
            refs.append([(v-mu)/sd for v in x])
        calc=[statistics.mean(v) for v in zip(*refs)]
        check('independent_stdlib_z_'+axis,np.allclose(calc,df[FIELDS[axis]],rtol=1e-12,atol=1e-12))
    for row in pairs.itertuples():
        if row.metric not in FIELDS or not row.eligible5: continue
        aa=groups[row.patient,3][FIELDS[row.metric]].dropna().tolist(); bb=groups[row.patient,row.reference][FIELDS[row.metric]].dropna().tolist()
        if aa and bb: check('independent_pair_'+row.patient+'_'+str(row.reference)+'_'+row.metric,np.isclose(statistics.median(aa)-statistics.median(bb),row.delta,rtol=1e-12,atol=1e-12))
    for row in summaries.itertuples():
        p=pairs[(pairs.reference==row.reference)&(pairs.metric==row.metric)]
        col='depth_delta' if row.scope=='depth_subset' else 'delta'
        mask=p.eligible5 if row.scope=='primary5' else (p.eligible3 if row.scope=='sensitivity3' else p.eligible5&p.depth_evaluable)
        vals=p.loc[mask,col].dropna().tolist()
        check('independent_summary_'+str(row.reference)+'_'+row.metric+'_'+row.scope, (np.isnan(row.median_delta) if not vals else np.isclose(statistics.median(vals),row.median_delta)))
    for row in loos.itertuples():
        vals=pairs.loc[(pairs.reference==row.reference)&(pairs.metric==row.metric)&pairs.eligible5&(pairs.patient!=row.omitted_patient),'delta'].dropna().tolist()
        check('independent_LOO_'+str(row.reference)+'_'+row.metric+'_'+row.omitted_patient,(np.isnan(row.median_delta) if not vals else np.isclose(statistics.median(vals),row.median_delta)))
    independent_meh=[]
    for row in df.itertuples(index=False,name=None): pass  # no implicit candidate assignment
    for key in keys:
        r=expr.loc[key]
        m=any(r['count_'+g]>0 for g in ['TCF7','LEF1','IL7R']); e=r['count_GZMK']>0; h=sum(r['count_'+g]>0 for g in NEW['HLAII'])>=2
        independent_meh.append(bool(m and e and h))
    check('independent_raw_count_MEH',independent_meh==df.MEH.tolist())
    oldcounts=pd.read_csv(TAB/(OLD+'PhaseB_core_cluster_by_source_counts.csv'))
    for r in oldcounts.itertuples(): check('frozen_count_'+r.gsm+'_'+str(r.cluster),int(((df.gsm==r.gsm)&(df.cluster==r.cluster)).sum())==r.n)
    for a in hashes:
        same=sha(ROOT/a['path'])==a['sha256'];a['post_match']=same;check('post_hash_'+Path(a['path']).name,same)
    save(pd.DataFrame(hashes),'input_integrity_post');save(pd.DataFrame(CHECKS),'numeric_checks')
    write_json(RUN/'numeric_complete.json',dict(status='NUMERIC_COMPLETE',at=now(),checks=len(CHECKS),all_pass=all(x['passed'] for x in CHECKS),core=2698,patients=12,clustering=False,candidate_reselection=False,tests=False,server=False,script_sha256=sha(__file__)))
    log(f'NUMERIC COMPLETE: {len(CHECKS)} checks PASS; await figures and scientific report.')

def figures():
    if not (RUN/'numeric_complete.json').exists(): raise RuntimeError('Numeric receipt absent')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    pairs=read('paired_differences'); summary=read('effect_summary'); codes=read('codetection_by_patient_state')
    fig,axes=plt.subplots(1,3,figsize=(14.5,5.6),sharey=True,sharex=True)
    for ax,ref in zip(axes,[1,0,4]):
        for i,metric in enumerate(FIELDS):
            d=pairs[(pairs.reference==ref)&(pairs.metric==metric)&pairs.eligible5]
            for j,r in enumerate(d.itertuples()):
                yy=i+(j-(len(d)-1)/2)*.035
                ax.scatter(r.delta,yy,color='#a86324' if r.patient=='carotid_6' else '#547f99',marker='s' if r.patient=='carotid_6' else 'o',s=36,alpha=.9)
            s=summary[(summary.reference==ref)&(summary.metric==metric)&(summary.scope=='primary5')].iloc[0]
            ax.scatter(s.median_delta,i,marker='|',s=300,color='#222222',linewidths=2)
        ax.axvline(0,color='#777',lw=.8); ax.set_title(f'C3 - C{ref} | patients n={int(d.eligible5.sum())}')
        ax.set_xlabel('Within-patient median score difference');ax.set_yticks(range(5),LABELS);ax.invert_yaxis();ax.grid(axis='x',alpha=.15)
    fig.suptitle('GSE253903 | fixed states, patient-level descriptive differences',fontsize=14)
    fig.text(.02,.015,'Each dot = one patient; square = carotid_6; black tick = equal-patient median. No P values. Axes are distinct RNA programs, not comparable absolute activities.\nFrozen core: 2,698 cells; no cell reselection. Existing memory/effector/cytotoxic scores + two fixed descriptive axes. design_v1 / run01',fontsize=9)
    fig.tight_layout(rect=[0,.11,1,.94])
    for ext in ['png','pdf']:
        path=FIG/f'{TASK}_01_patient_differences.{ext}'
        if path.exists(): raise FileExistsError(path)
        fig.savefig(path,dpi=180,bbox_inches='tight')
    plt.close(fig)
    fig,axes=plt.subplots(1,3,figsize=(15,6.0),gridspec_kw={'width_ratios':[1.25,1,1]})
    pts=codes.patient.drop_duplicates().tolist(); mat=codes.pivot(index='patient',columns='cluster',values='MEH_fraction').reindex(pts)
    im=axes[0].imshow(mat.values*100,cmap='Blues',vmin=0,vmax=100,aspect='auto')
    for i,pt in enumerate(pts):
        for cl in range(7):
            r=codes[(codes.patient==pt)&(codes.cluster==cl)].iloc[0]
            text='NA' if not r.N else f'{int(r.MEH_n)}/{int(r.N)}'
            axes[0].text(cl,i,text,ha='center',va='center',fontsize=7,color='white' if r.MEH_fraction>.55 else '#222')
    axes[0].set_xticks(range(7),[f'C{i}' for i in range(7)]);axes[0].set_yticks(range(len(pts)),[x.replace('carotid_','P') for x in pts]);axes[0].set_title('Same-cell combination: n / group N')
    cb=fig.colorbar(im,ax=axes[0],shrink=.65,pad=.03);cb.set_label('M + GZMK + HLA-II detected (%)')
    names=['primary5','depth_same_patients_full','depth_subset'];colors=['#333333','#c18442','#417e9d'];marks=['o','s','D']
    for ax,ref in zip(axes[1:],[1,0]):
        for i,metric in enumerate(FIELDS):
            for j,(scope,c,m) in enumerate(zip(names,colors,marks)):
                s=summary[(summary.reference==ref)&(summary.metric==metric)&(summary.scope==scope)].iloc[0]
                ax.scatter(s.median_delta,i+(j-1)*.16,c=c,marker=m,s=38,label=scope if i==0 else None)
        ax.axvline(0,c='#888',lw=.8);ax.set_yticks(range(5),LABELS);ax.invert_yaxis();ax.set_title(f'C3 - C{ref}: depth context');ax.set_xlabel('Equal-patient median difference');ax.grid(axis='x',alpha=.15)
        ax.legend(['All primary','Same patients, full','Depth overlap'],loc='best',fontsize=8)
    fig.suptitle('Same-cell evidence, source concentration and depth sensitivity',fontsize=14)
    fig.text(.02,.015,'M = TCF7/LEF1/IL7R detected; HLA-II = at least 2 of HLA-DRA/HLA-DRB1/CD74. Detection is not identity certification.\nC3: 200/303 cells from carotid_6; C4: 179/241 from carotid_13. C6 remains mixed-RNA unresolved. Depth subset is not exact matching.\nAll three references, patient counts and leave-one-patient-out results are reported in CSVs; no symptom/disease tests. design_v1 / run01',fontsize=9)
    fig.tight_layout(rect=[0,.14,1,.94])
    for ext in ['png','pdf']:
        path=FIG/f'{TASK}_02_combination_depth.{ext}'
        if path.exists(): raise FileExistsError(path)
        fig.savefig(path,dpi=180,bbox_inches='tight')
    plt.close(fig)
    write_json(RUN/'figures_complete.json',dict(at=now(),status='RENDERED_AWAITING_VISUAL_QA',png=2,pdf=2))
    log('Two static PNG/PDF figures rendered; no new scientific calculation.')

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('stage',choices=['preflight','run','figures']);args=parser.parse_args()
    try: {'preflight':preflight,'run':mainrun,'figures':figures}[args.stage]()
    except Exception:
        log('ERROR\n'+traceback.format_exc()); raise
