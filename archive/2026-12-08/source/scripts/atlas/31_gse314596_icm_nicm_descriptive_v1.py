"""Frozen, table-only ICM/NICM exploration. No expression or scientific inference.
Run preflight first; execution is guarded against an existing run.
"""
import os
for _k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k] = '1'
import argparse, csv, hashlib, itertools, json, platform, shutil, sys, traceback
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
TASK = 'HUMAN-GSE314596-ICM-NICM-STATE-COMPARISON-01'
BASE = ROOT/'results/HUMAN_GSE314596_ICM_NICM_STATE_COMPARISON_01_v1'
RUN = BASE/'run01'
TABLE = RUN/'tables'
AXES = ['cytotoxic_terminal','GZMK_transitional','IFN_response','cycling','immediate_early_stress','activation_HLAII']
ICM = ['sample11','sample16','sample18','sample20','sample46','sample48','sample50','WashU2']
NICM = ['sample10','sample14','sample22','sample23','sample24','sample25','sample36','sample44','WashU1']
P17 = ICM+NICM
ALL = P17+['sample19','sample37','sample47']
COLORS = {'ICM':'#265D86','NICM':'#BA781D'}
QA = []

def now(): return datetime.now(timezone.utc).isoformat()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def dump(p,x):
    Path(p).parent.mkdir(parents=True,exist_ok=True)
    Path(p).write_text(json.dumps(x,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf-8')
def emit(event,**kw):
    with (RUN/'logs/execution.jsonl').open('a',encoding='utf-8') as f:
        f.write(json.dumps({'utc':now(),'event':event,**kw},ensure_ascii=False)+'\n')
    print(event,kw,flush=True)
def check(name,ok,detail=''):
    QA.append({'check':name,'pass':bool(ok),'detail':str(detail)})
    if not ok: raise AssertionError(name+': '+str(detail))
def read(name): return pd.read_csv(ROOT/'results/tables'/name)
def save(name,x):
    if not isinstance(x,pd.DataFrame): x=pd.DataFrame(x)
    x.to_csv(TABLE/(name+'.csv'),index=False,encoding='utf-8-sig',na_rep='NA')
def exact_synthetic(x,n):
    obs=np.mean(x[:n])-np.mean(x[n:]); vals=[]
    for ids in itertools.combinations(range(len(x)),n):
        mask=np.zeros(len(x),bool); mask[list(ids)]=True
        vals.append(np.mean(x[mask])-np.mean(x[~mask]))
    return sum(abs(v)>=abs(obs)-1e-12 for v in vals)/len(vals),len(vals)

def preflight():
    tests=[]
    p,n=exact_synthetic(np.array([1.,2.,3.,4.]),2)
    assert n==6 and abs(p-1/3)<1e-12; tests.append('synthetic_exact_two_sided_6_assignments')
    a=pd.Series([0.,np.nan,0.2]); assert a.mean()==0.1 and a.notna().sum()==2
    tests.append('zero_is_observed_NA_is_missing')
    assert abs(np.mean([1/10,9/10])-.5)<1e-12
    assert np.mean([1/10,9/100]) != 10/110; tests.append('equal_unit_not_pooled_weight')
    X=np.array([[1,0,0],[1,0,1],[1,1,0],[1,1,1]],float)
    assert np.allclose(np.linalg.lstsq(X,np.array([1,4,3,6]),rcond=None)[0],[1,2,3])
    tests.append('descriptive_OLS_coefficient')
    assert not all([True]*4+[False]); tests.append('complete_five_reference_pair_required')
    fig,ax=plt.subplots(); ax.scatter([0,1],[0,1]); fig.canvas.draw(); plt.close(fig)
    tests.append('static_figure_renderer_synthetic')
    dump(BASE/'environment_preflight_v1.json',{'status':'PASS','utc':now(),'python':sys.version,
         'executable':sys.executable,'platform':platform.platform(),'numpy':np.__version__,
         'pandas':pd.__version__,'scipy':'NOT_REQUIRED_NOT_INSTALLED','matplotlib':matplotlib.__version__,
         'workers':1,'internal_threads':1,'memory_budget_GB':2,'tests':tests,'real_data_read':False})
    print('PREFLIGHT PASS',tests)

def execute(resume_m0=False):
    check('environment_preflight',json.loads((BASE/'environment_preflight_v1.json').read_text())['status']=='PASS')
    if RUN.exists() and not resume_m0: raise RuntimeError('run01 exists: do not rerun; diagnose and resume only incomplete work')
    if resume_m0:
        assert (RUN/'logs/failure.txt').exists() and not (RUN/'tables/primary_group_summary.csv').exists()
        assert not (RUN/'receipts/numeric_complete.json').exists()
    for d in ['tables','figures','logs','receipts']: (RUN/d).mkdir(parents=True,exist_ok=True)
    for f in ['PROJECT_CURRENT.md','STATUS.md']:
        if not resume_m0: shutil.copy2(ROOT/f,RUN/'receipts'/(f+'.before'))
    freeze=json.loads((ROOT/'results/tables'/f'{TASK}_design_freeze_v1.json').read_text(encoding='utf-8-sig'))
    emit('AUTHORIZATION',user_text='按此任务书一次完成限定探索',scope='frozen descriptive execution only')
    check('taskbook_hash',sha(ROOT/freeze['taskbook'])==freeze['taskbook_sha256'])
    inputs=[]
    for r in freeze['inputs']:
        actual=sha(ROOT/r['path']); b=(ROOT/r['path']).stat().st_size
        check('input_'+r['path'],actual==r['sha256'] and b==r['bytes'])
        inputs.append({**r,'pre_sha256':actual,'pre_bytes':b})
    save('input_pre',inputs)
    dump(RUN/'receipts'/('execution_resume_authorization.json' if resume_m0 else 'execution_authorization.json'),{'utc':now(),'task':TASK,'user_authorization':'按此任务书一次完成限定探索',
         'taskbook_sha256':freeze['taskbook_sha256'],'script_sha256':sha(__file__),
         'patient_inference_authorized':False,'server_contact':False,'workers':1,'internal_threads':1})
    cw=read('GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv')
    check('crosswalk26',len(cw)==26 and cw.sampleID.is_unique)
    receipt=cw.copy()
    receipt['certified_patient_id']=pd.NA
    receipt['biological_independence']='NOT_ESTABLISHED_BY_DIRECT_SAMPLE_PATIENT_DICTIONARY'
    receipt['pool_or_repeated_sampling_status']='UNKNOWN_NOT_ASSUMED_ABSENT'
    receipt['permitted_level']='WORKING_SAMPLE_DESCRIPTIVE'
    receipt['P_value_CI_permission']='NOT_AUTHORIZED'
    receipt['P17']=receipt.sampleID.isin(P17)
    save('independence_receipt_before_outcomes',receipt)
    emit('INDEPENDENCE_LOCKED_BEFORE_OUTCOMES',level='WORKING_SAMPLE_DESCRIPTIVE',patients_certified=0)
    meta=read('atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv')
    # Explicit pre-outcome path correction: accepted exact-score overlay, not a new score.
    repair_rel='results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reviewed_metadata_repaired.csv'
    repair_sha='2ec1670e14086c5ba673201d25172c51e4a59251395a930730034727589283a6'
    check('accepted_score_overlay_hash',sha(ROOT/repair_rel)==repair_sha)
    oldtext=pd.read_csv(ROOT/freeze['inputs'][0]['path'],dtype=str,keep_default_na=False).set_index('barcode').sort_index()
    newtext=pd.read_csv(ROOT/repair_rel,dtype=str,keep_default_na=False).set_index('barcode').sort_index()
    nonscore=[c for c in oldtext if not c.startswith('scrublet_')]
    check('overlay_exact_nonscrublet_fields',oldtext[nonscore].equals(newtext[nonscore]))
    mask=oldtext.dataset.eq('GSE314596')
    check('overlay_GSE314596_same_boolean_high_and_coverage',oldtext.loc[mask,['scrublet_high_gt_0_2','scrublet_score_available']].equals(newtext.loc[mask,['scrublet_high_gt_0_2','scrublet_score_available']]))
    newmeta=pd.read_csv(ROOT/repair_rel)
    meta=meta.drop(columns='scrublet_score').merge(newmeta[['barcode','scrublet_score']],on='barcode',validate='1:1')
    inputs.append({'path':repair_rel,'bytes':(ROOT/repair_rel).stat().st_size,'sha256':repair_sha,'pre_sha256':repair_sha,'pre_bytes':(ROOT/repair_rel).stat().st_size})
    dump(RUN/'receipts/scrublet_path_erratum_freeze.json',{'utc':now(),'before_group_outcomes':True,
        'original_taskbook_preserved_sha256':freeze['taskbook_sha256'], 'accepted_overlay':repair_rel,'sha256':repair_sha,
        'controller_basis':'prior accepted exact-score repair; all non-scrublet fields identical; GSE314596 cutoff flags identical; other2993 high FALSE-to-NA historical repair is outside this comparison',
        'scope':'only numeric scrublet score source binding corrected; memberships remain original reviewed metadata',
        'threshold_changes':False,'new_score_computation':False,'new_scientific_method':False})
    emit('SCRUBLET_SOURCE_PATH_ERRATUM_VERIFIED',non_scrublet_fields_unchanged=True,original_hash_preserved=True)
    sc=read('atlas_CD8_state01_cell_program_scores.csv')
    part=read('atlas_CD8_only_reviewed_partition_v1.csv')
    for nm,t in [('metadata',meta),('scores',sc),('partition',part)]:
        check(nm+'_unique16323',len(t)==16323 and t.barcode.is_unique)
        check(nm+'_exact_barcodes',set(t.barcode)==set(meta.barcode))
    check('candidate127_support473',int(meta.in_candidate127.sum())==127 and int(meta.in_supporting473.sum())==473)
    check('no_candidate_support_overlap',not (meta.in_candidate127 & meta.in_supporting473).any())
    scorecols=[c for c in sc if c.startswith('score_')]
    d=meta.merge(sc[['barcode','nCount_RNA','nFeature_RNA','cluster']+scorecols],on='barcode',validate='1:1')
    d=d.merge(part[['barcode','cd8_partition_reviewed_v1']],on='barcode',validate='1:1')
    check('old_cluster_agrees',d.cluster.astype(str).equals(d.cd8_partition_reviewed_v1.astype(str)))
    d=d[d.dataset=='GSE314596'].copy()
    d['unit']=d.sample_id
    d['candidate']=d.in_candidate127
    d['logdepth']=np.log1p(d.nCount_RNA)
    check('13330_121_26',len(d)==13330 and int(d.candidate.sum())==121 and d.unit.nunique()==26)
    check('all_scores_present',d[scorecols].notna().all().all())
    check('scrublet_complete',d.scrublet_score.notna().all())
    check('positive_depth',d.nCount_RNA.gt(0).all() and d.nFeature_RNA.gt(0).all())
    group=cw.set_index('sampleID').author_HF.to_dict()
    check('HF_P17',all(group[x]=='ICM' for x in ICM) and all(group[x]=='NICM' for x in NICM))
    d['group']=d.unit.map(group)
    check('no_unmapped_unit',d.group.notna().all())
    check('P17_counts',len(d[d.unit.isin(ICM)])==2930 and d.loc[d.unit.isin(ICM),'candidate'].sum()==31 and len(d[d.unit.isin(NICM)])==5930 and d.loc[d.unit.isin(NICM),'candidate'].sum()==45)
    defs=read('atlas_CD8_B1_function01_program_definitions.csv')
    defs['role_in_current_task']=np.where(defs.program.isin(AXES),'six_fixed_secondary_axes',np.where(defs.program.isin(['memory_preserving_candidate','naive_Tcm','activation_dysfunction_context']),'definition_related_background_only','lineage_boundary_only'))
    save('program_definition_overlap',defs)
    pairs=read('atlas_CD8_B1_match_tr1_candidate_reference_membership.csv')
    refs=pairs[pairs.reference_ratio=='TR1_primary_1to5'].copy()
    pc=pairs[pairs.population_role=='candidate_primary_126'].copy()
    check('126_630_unique_reference',len(pc)==126 and len(refs)==630 and refs.barcode.is_unique)
    check('references_disjoint',not set(refs.barcode)&set(meta.loc[meta.in_candidate127|meta.in_supporting473,'barcode']))
    check('five_refs_each',refs.groupby('pairing_candidate_barcode').size().eq(5).all() and set(refs.pairing_candidate_barcode)==set(pc.barcode))
    mcheck=refs.merge(pc[['barcode','stratum_id']],left_on='pairing_candidate_barcode',right_on='barcode',suffixes=('','_c'))
    check('same_stratum',mcheck.stratum_id.eq(mcheck.stratum_id_c).all())
    tr=read('atlas_CD8_B1_match_tr1_program_unit_effects.csv')
    tr=tr[(tr.reference_version=='TR1_primary_1to5')&(tr.dataset=='GSE314596')].copy()
    tr['unit']=tr.unit_id; tr['view']='matched_deviation'
    v1=read('atlas_CD8_B1_function01_program_unit_effects.csv')
    v1=v1[(v1.reference_ratio=='primary_1to5')&(v1.dataset=='GSE314596')].copy()
    v1['unit']=v1.unit_id; v1['view']='matched_deviation'
    check('tr1_unit_program_unique',not tr.duplicated(['unit','program']).any())
    save('historical_matching_balance_limitations',read('atlas_CD8_B1_match_tr1_failing_strata_v1_vs_tr1.csv'))
    lookup=d.set_index('barcode')
    pairaudit=[]
    for bc,r in refs.groupby('pairing_candidate_barcode',sort=True):
        if bc not in lookup.index: continue
        cb=lookup.loc[bc]; rb=lookup.loc[r.barcode]
        pairaudit.append({'candidate_barcode':bc,'unit':cb.unit,'cluster':cb.cluster,'stratum_id':r.stratum_id.iloc[0],
            'candidate_high':bool(cb.scrublet_score>0.2),'n_reference_high':int(rb.scrublet_score.gt(.2).sum()),
            'pair_survives':bool(cb.scrublet_score<=.2 and rb.scrublet_score.le(.2).all()),'n_original_reference':len(r)})
    pa=pd.DataFrame(pairaudit); save('scrublet_original_pair_retention',pa)
    def reconstruct(keep):
        strata=[]
        for st,p in pa[keep].groupby('stratum_id'):
            cb=lookup.loc[p.candidate_barcode]
            rb=lookup.loc[refs.loc[refs.pairing_candidate_barcode.isin(p.candidate_barcode),'barcode']]
            for program in AXES:
                strata.append({'unit':p.unit.iloc[0],'program':program,'stratum_id':st,
                    'n_candidate':len(cb),'n_reference':len(rb),'effect_score':cb['score_'+program].mean()-rb['score_'+program].mean()})
        st=pd.DataFrame(strata)
        u=st.groupby(['unit','program'],as_index=False).agg(effect_score=('effect_score','median'),n_strata=('stratum_id','size'))
        u['view']='matched_deviation'; return st,u
    oldst,oldunit=reconstruct(np.ones(len(pa),bool))
    comp=oldunit.merge(tr[['unit','program','effect_score']],on=['unit','program'],suffixes=('_rebuilt','_frozen'),validate='1:1')
    check('TR1_existing_unit_effect_reproduction',len(comp)==len(tr[tr.program.isin(AXES)]) and np.max(abs(comp.effect_score_rebuilt-comp.effect_score_frozen))<1e-12)
    save('TR1_effect_arithmetic_reconciliation',comp)
    sst,stu=reconstruct(pa.pair_survives)
    save('scrublet_matched_retained_strata',sst)
    save('scrublet_matched_retained_units',stu)
    matchn=pa.groupby('unit').size().to_dict(); scrubmatchn=pa[pa.pair_survives].groupby('unit').size().to_dict()

    def summarize(cells,matched,pooled=False,minimum=0,matchcounts=None):
        cells=cells.copy(); mt=matched.copy()
        if pooled:
            cells['unit']=cells.unit.replace({'sample37':'sample37_sample47_block','sample47':'sample37_sample47_block'})
            # This frozen hypothetical block uses candidate-count weighted program deviations;
            # two original units remain distinct exact strata (no new matching).
            mt['weight']=mt.unit.map(matchcounts or matchn)
            mt['unit']=mt.unit.replace({'sample37':'sample37_sample47_block','sample47':'sample37_sample47_block'})
            mt['weighted']=mt.effect_score*mt.weight
            mt=mt.groupby(['unit','program'],as_index=False).agg(weighted=('weighted','sum'),weight=('weight','sum'))
            mt['effect_score']=mt.weighted/mt.weight
        result=[]
        for unit,g in cells.groupby('unit',sort=True):
            cand=g[g.candidate]; nc=len(cand)
            common={'unit':unit,'group':g.group.iloc[0],'n_CD8':len(g),'n_candidate':nc,
                    'support':'NO_CANDIDATE' if nc==0 else ('LOW_CELL_SUPPORT' if nc<3 else 'OBSERVED'),
                    'nCount_CD8_median':g.nCount_RNA.median(),'nFeature_CD8_median':g.nFeature_RNA.median(),
                    'logdepth_CD8_median':g.logdepth.median(),
                    'logdepth_candidate_median':cand.logdepth.median(),'nFeature_candidate_median':cand.nFeature_RNA.median()}
            result.append({**common,'view':'proportion','program':'candidate_CD8','value':100*nc/len(g),'na_reason':''})
            for program in AXES:
                m=mt[(mt.unit==unit)&(mt.program==program)]
                cv=cand['score_'+program].mean() if nc>=minimum else np.nan
                mv=m.effect_score.iloc[0] if len(m)==1 and nc>=minimum else np.nan
                for view,val,reason in [
                    ('candidate_absolute',cv,'NO_CANDIDATE_OR_BELOW_MINIMUM'),
                    ('matched_deviation',mv,'NO_COMPLETE_FROZEN_MATCH_OR_BELOW_MINIMUM'),
                    ('all_CD8',g['score_'+program].mean(),'')]:
                    result.append({**common,'view':view,'program':program,'value':val,'na_reason':reason if pd.isna(val) else ''})
        return pd.DataFrame(result)

    units=summarize(d,tr)
    coverage=units[units.view=='proportion'].copy().merge(cw,left_on='unit',right_on='sampleID',validate='1:1')
    coverage['P17']=coverage.unit.isin(P17)
    check('crosswalk_count_reconciliation',coverage.n_CD8_x.eq(coverage.n_CD8_y).all() and coverage.n_candidate.eq(coverage.n_candidate127).all())
    save('all26_sample_coverage_and_inclusion',coverage)
    save('all26_unit_endpoints',units)
    # Existing definition-related and boundary programs are descriptive context, not secondary endpoints.
    background=[]
    for unit,g in d.groupby('unit'):
        for col in scorecols:
            if col[6:] in AXES: continue
            background.append({'unit':unit,'group':group[unit],'program':col[6:],'candidate_mean':g.loc[g.candidate,col].mean(),
                'all_CD8_mean':g[col].mean(),'n_candidate':int(g.candidate.sum()),'interpretation':'DEFINITION_OR_LINEAGE_BACKGROUND_NOT_NEW_IDENTITY_EVIDENCE'})
    save('definition_and_lineage_background',background)
    summaries=[]; scenunit=[]
    def add_scenario(name,ud):
        ud=ud[ud.group.isin(['ICM','NICM'])].copy(); ud.insert(0,'scenario',name); scenunit.append(ud)
        for (view,program),t in ud.groupby(['view','program']):
            row={'scenario':name,'view':view,'program':program,'effect_unit':'percentage_points' if view=='proportion' else 'existing_score_units',
                 'P_value':np.nan,'CI_lower':np.nan,'CI_upper':np.nan,'statistical_level':'WORKING_SAMPLE_DESCRIPTIVE'}
            for gr in ['ICM','NICM']:
                v=t.loc[t.group==gr,'value'].dropna(); gt=t[t.group==gr]
                for key,val in {'n_units_total':len(gt),'n_evaluable':len(v),'mean':v.mean(),'median':v.median(),
                    'q25':v.quantile(.25),'q75':v.quantile(.75),'min':v.min(),'max':v.max(),
                    'n_CD8':int(gt.n_CD8.sum()),'n_candidate':int(gt.n_candidate.sum()),
                    'candidate_positive_units':int(gt.n_candidate.gt(0).sum())}.items(): row[gr+'_'+key]=val
                row[gr+'_pooled_percent']=100*gt.n_candidate.sum()/gt.n_CD8.sum() if len(gt) else np.nan
            row['ICM_minus_NICM']=row['ICM_mean']-row['NICM_mean']
            row['NA_reason']='' if pd.notna(row['ICM_minus_NICM']) else 'NO_EVALUABLE_UNITS_IN_ONE_OR_BOTH_GROUPS'
            summaries.append(row)
    scenarios={'P17':P17,'U19':P17+['sample19'],'UALL':ALL,'UPAIR_drop37':[x for x in ALL if x!='sample37'],
        'UPAIR_drop47':[x for x in ALL if x!='sample47'],'UPAIR_drop_both':[x for x in ALL if x not in ['sample37','sample47']],
        'UGEO_drop10':[x for x in P17 if x!='sample10'],'drop_sample22':[x for x in P17 if x!='sample22']}
    for nm,ids in scenarios.items(): add_scenario(nm,units[units.unit.isin(ids)])
    add_scenario('UPAIR_hypothetical_pool',summarize(d[d.unit.isin(ALL)],tr,pooled=True))
    for sample in P17: add_scenario('LOO_'+sample,units[units.unit.isin([x for x in P17 if x!=sample])])
    for minimum in [3,5]: add_scenario('candidate_n_ge_'+str(minimum),summarize(d[d.unit.isin(P17)],tr,minimum=minimum))
    add_scenario('scrublet_le_0.2',summarize(d[d.unit.isin(P17)&d.scrublet_score.le(.2)],stu,matchcounts=scrubmatchn))
    v1unit=summarize(d[d.unit.isin(P17)],v1)
    add_scenario('historical_B1_v1',v1unit[v1unit.view=='matched_deviation'])
    ss=pd.DataFrame(summaries); su=pd.concat(scenunit,ignore_index=True)
    save('all_scenario_unit_endpoints',su); save('all_scenario_group_effects',ss)
    save('primary_group_summary',ss[ss.scenario=='P17'])
    save('linkage_swap_invariance',[{'scenario':'sample37_sample47_T1117_T1131_swap','HF_change':False,'action':'NO_DUPLICATE_TEST','reason':'both_author_HF_ICM; no patient covariates imputed'}])
    # Depth diagnostics and frozen type-7 quartiles.
    depth=[]
    for (unit,gr),g in d.groupby(['unit','group']):
        for pop,t in [('all_CD8',g),('candidate',g[g.candidate])]:
            for metric in ['nCount_RNA','nFeature_RNA','logdepth']:
                vals=t[metric]
                depth.append({'unit':unit,'group':gr,'population':pop,'metric':metric,'n':len(t),
                    'min':vals.min(),'q25':vals.quantile(.25),'median':vals.median(),'q75':vals.quantile(.75),'max':vals.max(),'P17':unit in P17})
    dp=pd.DataFrame(depth); save('depth_unit_distributions',dp)
    d17=d[d.unit.isin(P17)].copy(); edges=np.quantile(d17.nCount_RNA,[.25,.5,.75],method='linear')
    check('distinct_quartile_cutpoints',len(set(edges))==3)
    d17['depth_quartile']=np.searchsorted(edges,d17.nCount_RNA,side='left')+1
    q=d17.groupby(['group','depth_quartile'],as_index=False).agg(n_CD8=('barcode','size'),n_candidate=('candidate','sum'))
    q['candidate_percent']=100*q.n_candidate/q.n_CD8; save('P17_depth_quartile_candidate_proportion',q)
    dump(RUN/'receipts/depth_quartiles.json',{'population':'all_P17_CD8','method':'type7 linear; ties at upper boundary in lower bin','cutpoints':edges.tolist()})
    ov=[]
    for (pop,metric),g in dp[dp.P17].groupby(['population','metric']):
        a=g[g.group=='ICM']['median'].dropna(); b=g[g.group=='NICM']['median'].dropna()
        low=max(a.min(),b.min()); high=min(a.max(),b.max())
        ov.append({'population':pop,'metric':metric,'ICM_median_min':a.min(),'ICM_median_max':a.max(),'NICM_median_min':b.min(),
            'NICM_median_max':b.max(),'overlap_low':low,'overlap_high':high,'status':'RANGE_OVERLAP_NOT_BIAS_REMOVED' if low<=high else 'DEPTH_LIMITED'})
    save('depth_group_overlap',ov)
    ols=[]
    for (view,program),g in units[(units.unit.isin(P17))&units.view.isin(['proportion','candidate_absolute'])].groupby(['view','program']):
        for cov in (['logdepth_CD8_median','nFeature_CD8_median'] if view=='proportion' else ['logdepth_candidate_median','nFeature_candidate_median']):
            t=g.dropna(subset=['value',cov]); X=np.column_stack([np.ones(len(t)),(t.group=='ICM').astype(float),t[cov]])
            nI=int(t.group.eq('ICM').sum()); nN=int(t.group.eq('NICM').sum()); rank=np.linalg.matrix_rank(X)
            reason='' if len(t)>=8 and min(nI,nN)>=3 and rank==3 else 'INSUFFICIENT_UNITS_OR_RANK_DEFICIENT'
            beta=np.linalg.lstsq(X,t.value.to_numpy(),rcond=None)[0][1] if not reason else np.nan
            ols.append({'view':view,'program':program,'covariate':cov,'n_ICM':nI,'n_NICM':nN,'rank':rank,
                'descriptive_ICM_coefficient':beta,'NA_reason':reason,'P_value':np.nan,'SE':np.nan,'CI':np.nan})
    save('depth_OLS_descriptive_sensitivity',ols)
    cc=d.groupby(['unit','group','cluster'],as_index=False).agg(n_CD8=('barcode','size'),n_candidate=('candidate','sum'))
    full=pd.MultiIndex.from_product([sorted(d.unit.unique()),range(11)],names=['unit','cluster']).to_frame(index=False)
    cc=full.merge(cc,on=['unit','cluster'],how='left'); cc['group']=cc.unit.map(group)
    cc[['n_CD8','n_candidate']]=cc[['n_CD8','n_candidate']].fillna(0).astype(int)
    cc['within_unit_CD8_share']=cc.n_CD8/cc.groupby('unit').n_CD8.transform('sum'); save('old_NN11_cluster_composition',cc)
    high=d.assign(high=d.scrublet_score.gt(.2)).groupby('unit',as_index=False).agg(n_CD8=('barcode','size'),n_high=('high','sum'))
    hc=d[d.candidate].groupby('unit').scrublet_score.apply(lambda x:int(x.gt(.2).sum())).to_dict()
    high['n_candidate_high']=high.unit.map(hc).fillna(0).astype(int); high['n_complete_pairs']=high.unit.map(matchn).fillna(0).astype(int)
    high['n_pairs_retained']=high.unit.map(scrubmatchn).fillna(0).astype(int); save('scrublet_unit_coverage',high)
    conc=[]
    for scope,ids in [('P17',P17),('UALL',ALL),('all26',list(group))]:
        for gr in ['ICM','NICM','ALL']:
            t=units[(units.view=='proportion')&units.unit.isin(ids)]; t=t if gr=='ALL' else t[t.group==gr]
            if t.empty: continue
            shares=t.n_candidate/t.n_candidate.sum()
            conc.append({'scope':scope,'group':gr,'n_units':len(t),'n_candidates':int(t.n_candidate.sum()),'positive_units':int(t.n_candidate.gt(0).sum()),
                'largest_unit':t.loc[t.n_candidate.idxmax(),'unit'],'largest_candidate_share':shares.max(),'HHI':sum(shares**2)})
    save('candidate_concentration',conc)
    # Explicit background/source distributions; no clinical imputation or extra fitted covariates.
    save('source_background',cw.assign(P17=cw.sampleID.isin(P17)))
    # Independent stdlib count reconciliation (separate parser, no dataframe join).
    tally={}
    with (ROOT/'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv').open(encoding='utf-8-sig',newline='') as f:
        for r in csv.DictReader(f):
            if r['dataset']!='GSE314596': continue
            item=tally.setdefault(r['sample_id'],[0,0]); item[0]+=1; item[1]+=r['in_candidate127'].upper()=='TRUE'
    check('independent_all26_counts',all(tally[r.unit]==[r.n_CD8,r.n_candidate] for r in units[units.view=='proportion'].itertuples()))
    delta=100*(sum(tally[x][1]/tally[x][0] for x in ICM)/8-sum(tally[x][1]/tally[x][0] for x in NICM)/9)
    main=ss[(ss.scenario=='P17')&(ss.view=='proportion')].iloc[0]
    check('independent_primary_equal_weight_difference',abs(delta-main.ICM_minus_NICM)<1e-12)
    check('all_real_P_CI_NA',ss[['P_value','CI_lower','CI_upper']].isna().all().all())
    check('zero_candidate_programs_NA',units[(units.n_candidate==0)&units.view.eq('candidate_absolute')].value.isna().all())
    check('unmatched_sample11_effect_NA',units[(units.unit=='sample11')&units.view.eq('matched_deviation')].value.isna().all())
    check('LOO17_19_endpoints',len(ss[ss.scenario.str.startswith('LOO_')])==17*19)
    check('UPAIR_double_drop_equals_U19',np.allclose(ss[ss.scenario=='U19'].ICM_minus_NICM,ss[ss.scenario=='UPAIR_drop_both'].ICM_minus_NICM,equal_nan=True))
    interpretation=[]
    for r in ss[ss.scenario=='P17'].itertuples():
        loo=ss[(ss.view==r.view)&(ss.program==r.program)&ss.scenario.str.startswith('LOO_')].ICM_minus_NICM
        sens=ss[(ss.view==r.view)&(ss.program==r.program)&~ss.scenario.str.startswith('LOO_')&ss.scenario.ne('P17')]
        valid=sens.ICM_minus_NICM.dropna()
        interpretation.append({'view':r.view,'program':r.program,'primary_difference':r.ICM_minus_NICM,
            'LOO_min':loo.min(),'LOO_max':loo.max(),'LOO_same_direction':int((np.sign(loo)==np.sign(r.ICM_minus_NICM)).sum()),
            'LOO_total':len(loo),'prespecified_sensitivities_same_direction':int((np.sign(valid)==np.sign(r.ICM_minus_NICM)).sum()),
            'prespecified_sensitivities_evaluable':len(valid),'ICM_evaluable':r.ICM_n_evaluable,'NICM_evaluable':r.NICM_n_evaluable,
            'interpretation':'DESCRIPTIVE_DIRECTION_STABLE_IN_LOO' if (np.sign(loo)==np.sign(r.ICM_minus_NICM)).all() else 'DIRECTION_SENSITIVE_TO_UNIT',
            'limit':'patient independence unresolved; small candidate counts; same-RNA scores; no identity or causal claim'})
    it=pd.DataFrame(interpretation); save('interpretation_and_stability',it)
    # Standalone publication-style static figures explicitly required by frozen taskbook.
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':240})
    p=units[(units.view=='proportion')&units.unit.isin(P17)].set_index('unit').loc[P17].reset_index()
    fig,ax=plt.subplots(figsize=(11,6)); xx=np.arange(len(p))
    for i,r in p.iterrows():
        ax.scatter(i,r.value,color=COLORS[r.group],s=45,marker='o' if r.group=='ICM' else 's')
        ax.annotate(f'{r.n_candidate}/{r.n_CD8}',(i,r.value),xytext=(0,8),textcoords='offset points',ha='center',fontsize=8)
    ax.set_xticks(xx,p.unit,rotation=55,ha='right'); ax.set_ylabel('Frozen candidate / CD8 (%)'); ax.set_ylim(bottom=0,top=max(p.value)*1.22)
    ax.axvline(7.5,color='#888888',lw=.8); ax.set_title('GSE314596 | P17 working samples: 8 ICM and 9 NICM')
    ax.text(.01,.95,'ICM: blue circles | NICM: gold squares\nAll samples retained, including zero candidates',transform=ax.transAxes,va='top',fontsize=9)
    fig.text(.02,.01,'Counts above points. Working samples, not certified independent patients. Descriptive only; no P values. v1',fontsize=8)
    fig.tight_layout(rect=[0,.04,1,1]); fig.savefig(RUN/'figures/01_candidate_proportion.png'); plt.close(fig)
    ca=units[units.unit.isin(P17)&units.view.eq('candidate_absolute')]
    fig,axs=plt.subplots(2,3,figsize=(14,9),sharex=True)
    for ax,program in zip(axs.flat,AXES):
        t=ca[ca.program==program].set_index('unit').loc[P17]
        for i,(unit,r) in enumerate(t.iterrows()):
            if pd.notna(r.value):
                ax.scatter(i,r.value,color=COLORS[r.group],marker='o' if r.group=='ICM' else 's',s=36)
                ax.annotate(str(r.n_candidate),(i,r.value),xytext=(0,5),textcoords='offset points',ha='center',fontsize=8)
        ax.set_title(program.replace('_',' ')); ax.set_ylabel('Existing candidate mean score'); ax.axvline(7.5,color='#999999',lw=.6)
        ax.set_xticks(range(17),P17,rotation=70,ha='right'); ax.tick_params(axis='x',labelsize=8)
    fig.suptitle('Six frozen RNA axes | Candidate-positive units only (numbers = candidate cells)',fontsize=13)
    fig.text(.02,.01,'ICM blue circles; NICM gold squares. Zero candidates = NA (no point). Panels have separate y scales. No new scoring or inference. v1',fontsize=9)
    fig.tight_layout(rect=[0,.05,1,.96]); fig.savefig(RUN/'figures/02_six_candidate_programs.png'); plt.close(fig)
    fig,axs=plt.subplots(1,2,figsize=(12,5),gridspec_kw={'width_ratios':[1,2]})
    for ax,sel in [(axs[0],it[it.view=='proportion']),(axs[1],it[it.view=='candidate_absolute'])]:
        for i,r in enumerate(sel.itertuples()):
            ax.plot([r.LOO_min,r.LOO_max],[i,i],color='#555555',lw=2)
            ax.scatter(r.primary_difference,i,color='#265D86',s=45,zorder=3)
        ax.set_yticks(range(len(sel)),sel.program.str.replace('_',' ')); ax.axvline(0,color='#999999',lw=.8)
        ax.set_xlabel('ICM minus NICM (percentage points)' if len(sel)==1 else 'ICM minus NICM (existing score units)')
    axs[0].set_title('Candidate proportion'); axs[1].set_title('Candidate programs')
    fig.suptitle('P17 primary difference and leave-one-working-sample-out range')
    fig.text(.02,.01,'Points: primary estimate. Lines: observed LOO range, NOT confidence intervals. Other fixed sensitivities are in complete tables. v1',fontsize=8)
    fig.tight_layout(rect=[0,.07,1,.94]); fig.savefig(RUN/'figures/03_LOO_sensitivity.png'); plt.close(fig)
    post=[]
    for r in inputs:
        h=sha(ROOT/r['path']); check('unchanged_'+r['path'],h==r['pre_sha256'])
        post.append({**r,'post_sha256':h,'pre_post_same':h==r['pre_sha256']})
    save('input_pre_post',post)
    check('taskbook_unchanged',sha(ROOT/freeze['taskbook'])==freeze['taskbook_sha256'])
    check('STATUS_preserved',sha(ROOT/'STATUS.md')==sha(RUN/'receipts/STATUS.md.before'))
    save('qc_checks',QA)
    emit('DESCRIPTIVE_NUMERICS_COMPLETE',n_tables=len(list(TABLE.glob('*.csv'))),checks=len(QA),real_P_tests=0,
         real_expression_read=False,new_scoring=False,server_contact=False)
    dump(RUN/'receipts/numeric_complete.json',{'status':'DESCRIPTIVE_NUMERICS_COMPLETE_AWAITING_REVIEW','utc':now(),
        'inputs_unchanged':len(post),'checks_passed':len(QA),'memory_peak_note':'small CSVs only; budget 2GB',
        'original_inputs_read_only':True,'RDS_or_expression_read':False,'permutation_on_real_data':False,'next':'visual QA and report only'})
    print(ss[(ss.scenario=='P17')].to_string(index=False))

if __name__=='__main__':
    ap=argparse.ArgumentParser(); ap.add_argument('mode',choices=['preflight','execute','resume-m0']); args=ap.parse_args()
    if args.mode=='preflight': preflight()
    else:
        try: execute(resume_m0=args.mode=='resume-m0')
        except Exception as exc:
            if (RUN/'logs').exists():
                fname='failure.txt' if not (RUN/'logs/failure.txt').exists() else 'failure_'+datetime.now().strftime('%H%M%S')+'.txt'
                (RUN/'logs'/fname).write_text(traceback.format_exc(),encoding='utf-8')
                emit('STOPPED_TECHNICAL_OR_INPUT_ERROR',error=repr(exc))
            raise
