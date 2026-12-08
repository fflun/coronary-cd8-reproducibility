"""MA-R2 frozen native-sidecar analysis. No RDS read, new UCell, labels or p-values."""
import os
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
from pathlib import Path
import sys,json,hashlib,platform,traceback,datetime,inspect,resource
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
import scipy
from scipy.stats import rankdata

BASE=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1')
RUN=BASE/'results/MA_R2_v1/run01'; CTL=RUN/'report/control'; SEED=20260908
COHORTS=['Wang2023','Lavillegrand2024','Slenders2022','Cochain2018','Winkels2018']
PAIRS=[('memory_preservation',b) for b in ['checkpoint_context','naive_Tcm','GZMK_associated','cytotoxic']]+[('checkpoint_context',b) for b in ['activation_context','IFN_response','IEG_stress','cycling','terminal_exhaustion']]
DISJOINT=(['Slamf6','Id3','Bcl6','Myb'],['Ccr7','Sell','Il7r','Klf2','S1pr1'])
CHECKS=[]
def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def put(df,n):df.to_csv(RUN/'tables'/f'{n}.csv',index=False,na_rep='NA',float_format='%.17g')
def log(s):
    msg=datetime.datetime.now().astimezone().isoformat()+' '+s
    print(msg,flush=True)
    with (RUN/'logs/active.log').open('a') as f:f.write(msg+'\n')
def ck(name,b,detail=''):
    CHECKS.append(dict(check=name,passed=bool(b),detail=str(detail)))
    if not b:raise RuntimeError(name+': '+str(detail))
def rd(p):return pd.read_csv(CTL/p)
def s1(n):return rd('results/MA_S1_v1/run01/tables/'+n+'.csv')
def corr(x,y):
    return float(np.corrcoef(x,y)[0,1])
def association(x,y,count,feature,reason=''):
    x=np.asarray(x,float);y=np.asarray(y,float);n=len(x)
    out=dict(rho_raw=np.nan,rho_depth=np.nan,raw_status='NOT_EVALUABLE',depth_status='NOT_EVALUABLE',reason=reason,depth_reason=reason,design_rank=np.nan,residual_variance_A=np.nan,residual_variance_B=np.nan)
    if reason:return out
    if n<20:out.update(reason='N_LT20',depth_reason='N_LT20');return out
    if not np.isfinite(np.r_[x,y,count,feature]).all():out.update(reason='UNMEASURED_OR_NONFINITE',depth_reason='UNMEASURED_OR_NONFINITE');return out
    if np.unique(x).size<3 or np.unique(y).size<3:out.update(reason='SCORE_LT3_UNIQUE',depth_reason='SCORE_LT3_UNIQUE');return out
    a=rankdata(x,method='average');b=rankdata(y,method='average')
    out.update(rho_raw=corr(a,b),raw_status='EVALUABLE',reason='NONE')
    X=np.column_stack([np.ones(n),rankdata(np.log1p(count),method='average'),rankdata(feature,method='average')])
    # np.linalg.lstsq uses SVD with default machine-precision rank tolerance.
    betas,_,rnk,_=np.linalg.lstsq(X,np.column_stack([a,b]),rcond=None);out['design_rank']=int(rnk)
    if rnk<3:out['depth_reason']='DESIGN_RANK_LT3';return out
    res=np.column_stack([a,b])-X@betas;va,vb=np.var(res,axis=0)
    out.update(residual_variance_A=va,residual_variance_B=vb)
    if min(va,vb)<=1e-12:out['depth_reason']='RESIDUAL_VARIANCE_LE1e-12';return out
    out.update(rho_depth=corr(res[:,0],res[:,1]),depth_status='EVALUABLE',depth_reason='NONE');return out

def half_test(expr,raw,A,B):
    n=len(expr);genes=A+B;rows=[]
    for half,gs in [('A',A),('B',B)]:
        for g in gs:
            v=expr[g].to_numpy();r=raw[g].to_numpy();present=np.isfinite(v).all()
            det=int(np.sum(r>0)) if present else np.nan
            unique=int(np.unique(v).size) if present else 0
            rows.append(dict(half=half,gene=g,n_CD8=n,feature_present=present,detected_cells=det,gene_unique_values=unique,gene_qualifies=bool(present and det>=5 and unique>=2)))
    reason=[]
    if n<20:reason.append('N_LT20')
    if not all(x['feature_present'] for x in rows):reason.append('FIXED_FEATURE_NOT_MEASURED')
    if any(sum(x['gene_qualifies'] for x in rows if x['half']==half)<2 for half in ['A','B']):reason.append('HALF_LT2_GENES_DETECTED_GE5_NONCONSTANT')
    values=[]
    for gs in [A,B]:
        v=expr[gs].to_numpy()
        values.append(np.mean((rankdata(v,method='average',axis=0)-.5)/n,axis=1) if n and np.isfinite(v).all() else np.full(n,np.nan))
    uniques=[int(np.unique(v).size) if np.isfinite(v).all() else 0 for v in values]
    if min(uniques)<3:reason.append('HALF_SCORE_LT3_UNIQUE')
    return values,rows,';'.join(reason),uniques

def cohort_job(arg):
    co,meta,expr,raw,splits=arg; assoc=[]; eligibility=[];half_scores=[]
    for view in ['PRIMARY1757','EXCLUDE70']:
        sm=meta if view=='PRIMARY1757' else meta[~meta.Wang70]
        # Preserve a row for every original registered unit, even if view is empty.
        for unit in sorted(meta.registered_unit.unique()):
            sub=sm[sm.registered_unit==unit];ix=sub.index;e=expr.loc[ix];r=raw.loc[ix]
            tissue=meta.loc[meta.registered_unit==unit,'tissue'].iloc[0]
            base=dict(view=view,cohort=co,registered_unit=unit,tissue=tissue,n_CD8=len(sub))
            for p,A,B in splits+[('memory_naive_gene_disjoint',*DISJOINT)]:
                kind='split' if p!='memory_naive_gene_disjoint' else 'shared_gene_sensitivity'
                vals,genes,reason,nu=half_test(e,r,A,B)
                for row in genes:eligibility.append(dict(**base,kind=kind,test=p,**{k:v for k,v in row.items() if k!='n_CD8'}))
                result=association(*vals,sub.nCount_native.to_numpy(),sub.nFeature_native.to_numpy(),reason)
                assoc.append(dict(**base,kind=kind,test=p,half_A=';'.join(A),half_B=';'.join(B),A_unique=nu[0],B_unique=nu[1],**result))
                for k,a,b in zip(ix,*vals):half_scores.append(dict(view=view,cell_key=k,cohort=co,registered_unit=unit,test=p,half_A_score=a,half_B_score=b,eligibility_reason=reason or 'NONE'))
            for a,b in PAIRS:
                x=sub[a+'_score'].to_numpy();y=sub[b+'_score'].to_numpy()
                result=association(x,y,sub.nCount_native.to_numpy(),sub.nFeature_native.to_numpy())
                assoc.append(dict(**base,kind='axis_pair',test=a+'__'+b,half_A=a,half_B=b,A_unique=len(np.unique(x)),B_unique=len(np.unique(y)),**result))
    result=dict(associations=assoc,eligibility=eligibility,half_scores=half_scores,resources=dict(cohort=co,pid=os.getpid(),maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,inner_threads=os.environ['OPENBLAS_NUM_THREADS']))
    return result

def fixture_calc(i):
    rng=np.random.default_rng(SEED+i);n=100
    return association(rng.normal(size=n),rng.normal(size=n),rng.uniform(100,1000,n),rng.uniform(30,200,n))
def fixtures():
    out=[]
    def test(n,b):out.append(dict(check=n,passed=bool(b)));assert b,n
    test('average ties',np.array_equal(rankdata([0,2,2,4]),[1,2.5,2.5,4]))
    rng=np.random.default_rng(SEED);n=80;x=np.arange(n);c=rng.uniform(100,1000,n);f=rng.uniform(20,90,n)
    test('positive',np.isclose(association(x,x,c,f)['rho_raw'],1))
    test('negative',np.isclose(association(x,-x,c,f)['rho_raw'],-1))
    test('constant NA',association(x,np.ones(n),c,f)['reason']=='SCORE_LT3_UNIQUE')
    y=x.astype(float);y[0]=np.nan;test('missing NA',association(x,y,c,f)['reason']=='UNMEASURED_OR_NONFINITE')
    test('rank deficient no covariate drop',association(x,x,c,c)['depth_reason']=='DESIGN_RANK_LT3')
    test('zero residual NA',association(np.log1p(c),x,c,f)['depth_reason']=='RESIDUAL_VARIANCE_LE1e-12')
    n=2000;d=rng.normal(size=n);a=d+.3*rng.normal(size=n);b=d+.3*rng.normal(size=n)
    res=association(a,b,np.exp(d)*100,rng.uniform(10,100,n));test('shared depth attenuation',res['rho_raw']>.7 and abs(res['rho_depth'])<.15)
    exp=pd.DataFrame({g:np.arange(30,dtype=float) for g in ['a','b','c','d']},index=[f'k{i}' for i in range(30)])
    hs,ge,reason,nu=half_test(exp,exp,['a','b'],['c','d']);test('fixed genes rank means',not reason and np.allclose(hs[0],(np.arange(1,31)-.5)/30))
    z=exp.copy();z['a']=1;_,_,why,_=half_test(z,z,['a','b'],['c','d']);test('constant gene retained but eligibility fails','HALF_LT2' in why)
    z=exp.copy();z['a']=np.nan;_,_,why,_=half_test(z,z,['a','b'],['c','d']);test('fixed missing not replaced','FIXED_FEATURE_NOT_MEASURED' in why)
    order=rng.permutation(exp.index);rv,_,_,_=half_test(exp.loc[order],exp.loc[order],['a','b'],['c','d']);test('key/order invariant',np.allclose(pd.Series(rv[0],index=order).reindex(exp.index),hs[0]))
    serial=[fixture_calc(i) for i in range(5)]
    with ProcessPoolExecutor(max_workers=4) as pool:parallel=list(pool.map(fixture_calc,range(5)))
    test('serial vs4worker exact',serial==parallel)
    return pd.DataFrame(out)

def summary_table(assoc):
    rows=[]
    for (view,co,kind,test),sub in assoc.groupby(['view','cohort','kind','test'],sort=True):
        for metric in ['rho_raw','rho_depth']:
            v=sub[metric].dropna();n=len(v)
            rows.append(dict(view=view,cohort=co,kind=kind,test=test,metric=metric,n_registered_units=len(sub),n_evaluable_units=n,n_CD8_total=int(sub.n_CD8.sum()),median=v.median() if n else np.nan,q25=v.quantile(.25) if n else np.nan,q75=v.quantile(.75) if n else np.nan,min=v.min() if n else np.nan,max=v.max() if n else np.nan,positive_units=int((v>0).sum()),positive_fraction=float((v>0).mean()) if n else np.nan,status='COHORT_ESTIMATE' if n>=2 else 'DESCRIPTIVE_SINGLE_UNIT' if n==1 else 'NOT_EVALUABLE'))
    return pd.DataFrame(rows)
def classes(summary,splits):
    rows=[]
    for view in summary.view.unique():
        for p,_,_ in splits:
            sub=summary[(summary.view==view)&(summary.test==p)&(summary.kind=='split')]
            raw=sub[sub.metric=='rho_raw'].set_index('cohort');dep=sub[sub.metric=='rho_depth'].set_index('cohort')
            co=[c for c in COHORTS if raw.loc[c,'n_evaluable_units']>=2 and dep.loc[c,'n_evaluable_units']>=2]
            d=dep.loc[co,'median'];rr=raw.loc[co,'median'];frac=dep.loc[co,'positive_fraction']
            lou=[float(d.drop(c).median()) for c in co] if len(co)>1 else []
            support=bool(len(co)>=3 and (rr>0).all() and (d>0).all() and d.median()>=.2 and (frac>=2/3).all() and min(lou)>0)
            status='INSUFFICIENT_EVALUABLE_COVERAGE' if len(co)<3 else 'COHORT_CONSISTENT_PROGRAM_SUPPORT' if support else 'MIXED_OR_COHORT_DEPENDENT'
            rows.append(dict(view=view,program=p,n_evaluable_cohorts=len(co),evaluable_cohorts=';'.join(co),median_cohort_rho_depth=d.median() if len(d) else np.nan,all_raw_positive=bool((rr>0).all()) if len(rr) else False,all_depth_positive=bool((d>0).all()) if len(d) else False,all_cohort_positive_fraction_ge2of3=bool((frac>=2/3).all()) if len(frac) else False,min_leave_cohort_out_median=min(lou) if lou else np.nan,status=status,denominator_rule='ALL cohorts with >=2 raw AND >=2 depth-evaluable units; no positive-cohort selection'))
    return pd.DataFrame(rows)
def lodo(summary):
    rows=[]
    primary=summary[(summary.view=='PRIMARY1757')&summary.kind.isin(['split','axis_pair'])]
    for (kind,test,metric),sub in primary.groupby(['kind','test','metric']):
        for held in COHORTS:
            testrow=sub[sub.cohort==held].iloc[0];train=sub[(sub.cohort!=held)&(sub.n_evaluable_units>=2)]
            valid=len(train)>=2 and testrow.n_evaluable_units>=2
            ref=train['median'].median() if len(train)>=2 else np.nan
            rows.append(dict(kind=kind,test=test,metric=metric,held_out_cohort=held,n_reference_cohorts=len(train),reference_cohorts=';'.join(train.cohort),n_test_units=testrow.n_evaluable_units,reference_median=ref,reference_min=train['median'].min() if len(train)>=2 else np.nan,reference_max=train['median'].max() if len(train)>=2 else np.nan,test_median=testrow['median'] if testrow.n_evaluable_units>=2 else np.nan,test_unit_min=testrow['min'],test_unit_max=testrow['max'],direction_agrees=bool(np.sign(ref)==np.sign(testrow['median'])) if valid else None,status='RETROSPECTIVE_SOURCE_HELD_OUT' if valid else 'NOT_EVALUABLE',reason='NONE' if valid else 'TRAIN_LT2_COHORTS_OR_TEST_LT2_UNITS',external_validation=False))
    return pd.DataFrame(rows)

def main():
    if (RUN/'logs/active.log').exists():raise RuntimeError('Existing attempt; do not overwrite or restart')
    log('AUTHORIZED MA-R2 start; no RDS expression read; no human input; max4 workers')
    stage=pd.read_csv(RUN/'tables/staging_manifest.csv'); inputs=[];failed=False
    try:
        for r in stage.itertuples():
            p=Path(r.staged_path);h=sha(p);sz=p.stat().st_size
            inputs.append(dict(path=str(p),original_path=r.path,relative_path=r.relative_path,pre_sha256=h,expected_sha256=r.sha256,pre_bytes=sz))
            ck('input '+r.relative_path,h==r.sha256 and sz==r.bytes)
        fx=fixtures();put(fx,'fixture_checks');log('Synthetic fixtures passed before project calculations, including serial/4worker equivalence')
        lock=[('python',sys.version),('numpy',np.__version__),('pandas',pd.__version__),('scipy',scipy.__version__),('host',platform.node()),('workers',4),('inner_threads',1),('seed',SEED),('memory_budget_gb',8),('rank_method','average'),('half_formula','mean((rank(display)-0.5)/n) all fixed genes equal weight'),('depth_formula','Pearson of SVD OLS residuals of re-ranked half/UCell scores; intercept+rank(log1p nCount)+rank(nFeature)'),('min_n',20),('min_qualified_genes_each_half',2),('min_gene_detect_cells',5),('min_half_unique',3),('residual_variance_floor',1e-12),('lstsq_rcond','None'),('aggregate','equal-weight unit medians; raw/depth separate valid denominators'),('RDS_expression_read',False),('human_expression_signature_read',False),('preflight_load','33.46 on256CPU; available memory1437629MiB; adequate for4workers'),('code_sha256',sha(__file__))]
        put(pd.DataFrame(lock,columns=['parameter','value']),'resource_and_implementation_lock')
        sp=pd.read_csv(CTL/'results/tables/MA-R2_split_design_v1.tsv',sep='\t');splits=[(r.program,r.half_A.split(';'),r.half_B.split(';')) for r in sp.itertuples()]
        panels=pd.read_csv(CTL/'results/tables/MA-S1_mouse_programs_v1.tsv',sep='\t').set_index('program').genes.str.split(';').to_dict()
        ck('10 exact disjoint splits',len(splits)==10 and all(not set(a)&set(b) and set(a+b)==set(panels[p]) for p,a,b in splits))
        meta=s1('cell_program_scores').set_index('cell_key');flags=s1('thresholds_and_working_flags').set_index('cell_key');mk=s1('cell_marker_evidence');emb=s1('original_partition_embedding').set_index('cell_key')
        ck('1757 unique keys',len(meta)==1757 and meta.index.is_unique and not meta.index.hasnans)
        ck('sidecars same ordered keys',meta.index.equals(flags.index) and meta.index.equals(emb.index))
        ck('8clusters unchanged',meta.cluster.nunique()==8 and np.array_equal(meta.cluster,emb.cluster) and np.array_equal(flags.cluster,meta.cluster))
        ck('UMAP unchanged',np.allclose(meta[['UMAP1','UMAP2']],emb[['UMAP1','UMAP2']],atol=1e-12,rtol=0))
        units=rd('results/MA_U1_v1/run01/MA_U1_v1_comparability_units.csv');den=rd('results/MA_U1_v1/run01/MA_U1_v1_unit_denominators.csv')
        ck('29unit set',units.unit_id.is_unique and len(units)==29 and set(meta.registered_unit)==set(units.unit_id))
        observed=meta.groupby('registered_unit').size();den=den.set_index('unit_id')
        ck('unit denominators exact',set(observed.index)==set(den.index) and np.array_equal(observed,den.loc[observed.index,'n_CD8_KEEP']))
        ck('native depth valid',np.isfinite(meta[['nCount_native','nFeature_native']]).all().all() and (meta[['nCount_native','nFeature_native']]>0).all().all())
        tissue=units.set_index('unit_id').plaque_ATLO_other
        ck('reviewed tissue closure',np.array_equal(meta.tissue,tissue.loc[meta.registered_unit]))
        membership=rd('results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv');keep=membership[membership.CD8_status=='KEEP'].set_index('cell_key')
        ck('KEEP zero loss gain',len(keep)==1757 and set(keep.index)==set(meta.index))
        ck('cohort/unit mapping',np.array_equal(meta.cohort,keep.loc[meta.index,'dataset']) and np.array_equal(meta.registered_unit,keep.loc[meta.index,'biological_unit']))
        for n,count,present in [(70,70,True),(9,9,False)]:
            kk=rd(f'results/A1_TR1_IR2_v2_run03/tables/targeted_{n}_keys.csv').cell_key
            ck(f'boundary{n}',len(set(kk))==count and len(set(kk)&set(meta.index))==(count if present else 0))
        ck('13/10/3/0 frozen flags',flags.joint_flag.sum()==13 and (flags.loc[flags.joint_flag,'joint_class']=='UNRESOLVED').sum()==10 and (flags.joint_class=='joint_evidence_with_boundary').sum()==3 and (flags.joint_class=='cleaner_joint_evidence').sum()==0)
        ck('cell gene unique',not mk.duplicated(['cell_key','gene']).any())
        ck('full panel universe',set(mk.gene)==set(g for gs in panels.values() for g in gs) and len(mk)==1757*mk.gene.nunique())
        ck('NA measured semantics',np.array_equal(mk.measured, mk.raw_count.notna()) and np.array_equal(mk.measured,mk.display_log1p.notna()))
        measured=mk[mk.measured];expected=np.log1p(10000*measured.raw_count.to_numpy()/meta.loc[measured.cell_key,'nCount_native'].to_numpy())
        err=float(np.max(np.abs(expected-measured.display_log1p.to_numpy())))
        ck('native display formula <=1e-10',err<=1e-10,err)
        ck('raw nonnegative integer',np.all(measured.raw_count>=0) and np.all(measured.raw_count==np.floor(measured.raw_count)))
        for col in ['cohort','cluster','registered_unit']:ck('marker mapping '+col,np.array_equal(mk[col],meta.loc[mk.cell_key,col]))
        raw=mk.pivot(index='cell_key',columns='gene',values='raw_count').reindex(meta.index);expr=mk.pivot(index='cell_key',columns='gene',values='display_log1p').reindex(meta.index)
        cov=s1('native_feature_program_coverage')
        for r in cov.itertuples():
            v=raw.loc[meta.cohort.eq(r.cohort),r.gene]
            ck('coverage '+r.cohort+' '+r.program+' '+r.gene,v.notna().all() if r.feature_present else v.isna().all())
        pc=s1('panel_interpretability');ck('gdT remains NA',not pc.loc[pc.program.eq('gdT_boundary'),'interpretable'].any() and meta.gdT_boundary_score.isna().all())
        keyrows=meta[['cohort','cluster','registered_unit','tissue','Wang70']].reset_index();keyrows['closure']='UNCHANGED_1757';put(keyrows,'key_closure')
        put(meta.groupby(['cohort','registered_unit','tissue']).size().reset_index(name='n_CD8'),'unit_denominators')
        # Existing S1 descriptors are read-only snapshots, not rerun scoring.
        put(pc,'S1_axis_interpretability_readonly');put(flags.reset_index(),'S1_flags_readonly');put(mk[mk.cell_key.isin(flags.index[flags.joint_flag])],'S1_joint13_gene_evidence_readonly')
        put(s1('prespecified_sensitivity'),'S1_sensitivity_readonly')
        desc=[]
        for (co,u),sub in meta.groupby(['cohort','registered_unit']):
            for p in panels:
                v=sub[p+'_score'];covrow=pc[(pc.cohort==co)&(pc.program==p)].iloc[0]
                desc.append(dict(cohort=co,registered_unit=u,tissue=sub.tissue.iloc[0],program=p,n_CD8=len(sub),median_existing_UCell=v.median() if v.notna().any() else np.nan,q25=v.quantile(.25) if v.notna().any() else np.nan,q75=v.quantile(.75) if v.notna().any() else np.nan,status=covrow.status,role='S1_READONLY_AXIS_DESCRIPTION_NOT_SPLIT_VALIDATION'))
        put(pd.DataFrame(desc),'S1_all18_axis_description')
        args=[(co,meta[meta.cohort.eq(co)],expr.loc[meta.cohort.eq(co)],raw.loc[meta.cohort.eq(co)],splits) for co in COHORTS]
        log('M0 keys/export/coverage closed; starting5cohort jobs in4workers, each inner thread1')
        with ProcessPoolExecutor(max_workers=4) as pool:results=list(pool.map(cohort_job,args))
        all_assoc=[];all_elig=[];all_half=[];resources=[]
        for co,result in zip(COHORTS,results):
            sub=pd.DataFrame(result['associations']);put(sub,'worker_'+co);all_assoc.extend(result['associations']);all_elig.extend(result['eligibility']);all_half.extend(result['half_scores']);resources.append(result['resources']);log(co+' complete')
        assoc=pd.DataFrame(all_assoc).sort_values(['view','cohort','registered_unit','kind','test']).reset_index(drop=True)
        put(pd.DataFrame(all_elig),'feature_split_eligibility');put(pd.DataFrame(all_half),'cell_half_scores');put(pd.DataFrame(resources),'worker_resources')
        put(assoc[assoc.kind=='split'],'unit_split_coherence');put(assoc[assoc.kind=='axis_pair'],'unit_axis_associations');put(assoc[assoc.kind=='shared_gene_sensitivity'],'shared_gene_sensitivity')
        sm=summary_table(assoc);put(sm[sm.kind=='split'],'cohort_split_summary');put(sm[sm.kind!='split'],'cohort_axis_summary');cl=classes(sm,splits);put(cl,'program_consistency_class');ld=lodo(sm);put(ld,'LODO_source_consistency')
        # Predefined tissue and non-Wang summaries; never condition effect tests.
        wang=assoc[(assoc.view=='PRIMARY1757')&assoc.cohort.eq('Wang2023')].copy();wang['cohort']=wang['tissue'];ts=summary_table(wang);put(ts,'Wang_tissue_summary')
        primary=assoc[assoc.view=='PRIMARY1757'];removed=[];remaining=[]
        for co in COHORTS:
            counts=meta[meta.cohort==co].registered_unit.value_counts();ties=sorted(counts[counts==counts.max()].index);top=ties[0]
            removed.append(dict(cohort=co,removed_unit=top,n_removed=int(counts[top]),tie_n=len(ties),tie_rule='lexicographic unit id; largest n_CD8 not joint count'))
            sub=primary[(primary.cohort==co)&(primary.registered_unit!=top)].copy();sub['view']='LEAVE_LARGEST_N_UNIT';remaining.append(sub)
        put(pd.DataFrame(removed),'leave_largest_unit_definition');lous=summary_table(pd.concat(remaining));put(lous,'leave_largest_unit_summary')
        sens=[]
        for view,summary in [('PRIMARY1757',sm[sm.view=='PRIMARY1757']),('EXCLUDE70',sm[sm.view=='EXCLUDE70']),('NON_WANG',sm[(sm.view=='PRIMARY1757')&(sm.cohort!='Wang2023')]),('LEAVE_LARGEST_N_UNIT',lous)]:
            for (kind,test,metric),sub in summary.groupby(['kind','test','metric']):
                v=sub[sub.n_evaluable_units>=2]
                sens.append(dict(view=view,kind=kind,test=test,metric=metric,n_evaluable_cohorts=len(v),equal_cohort_median=v['median'].median() if len(v) else np.nan,status='DESCRIPTIVE' if len(v)>=2 else 'INSUFFICIENT_COHORTS',cohorts=';'.join(v.cohort)))
        put(pd.DataFrame(sens),'prespecified_sensitivity')
        put(pd.DataFrame([dict(level=l,status=s,limitation=d) for l,s,d in [
            ('selection-associated','S1_ONLY_READONLY','13flags and program-defined reference overlap are not validation'),('gene-disjoint but same-cell','MEASURED_INTERNAL_COHERENCE','same cells, shared library depth, retrospectively designed split'),('source-held-out retrospective','LODO_DIAGNOSTIC','all cohorts already observed in S1; not new external data'),('truly external','NONE','no unseen validation cohort'),('protein/function','NOT_ESTABLISHED','no protein or functional identity testing authorized')]]),'evidence_independence')
        put(pd.DataFrame([dict(target='mouse_target_identity',status='NOT_READY',reason='gdT coverage unresolved; joint13=10UNRESOLVED+3boundary; cleaner0; no cohort passes S1 representation; competing memory/activation not independently excluded; no truly external or protein/function proof',membership_change=False,downstream_authorized=False)]),'target_readiness')
        ck('all unit/view tests output',len(assoc)==29*2*20)
        ck('LODO10split9pairs5fold2metrics',len(ld)==190)
        ck('raw coefficients bounded',assoc.rho_raw.dropna().between(-1.000000001,1.000000001).all())
        ck('depth coefficients bounded',assoc.rho_depth.dropna().between(-1.000000001,1.000000001).all())
        log('M1/M2/M3 complete; outputs await independent QA and figures; no target relabeling')
        put(pd.DataFrame([dict(failure_count=0,cause='NONE')]),'failures')
    except Exception as e:
        failed=True;log('RETURN / INPUT OR IMPLEMENTATION CONFLICT: '+str(e));traceback.print_exc()
        put(pd.DataFrame([dict(failure_count=1,cause=str(e))]),'failures')
    finally:
        for r in inputs:
            p=Path(r['path']);r['post_sha256']=sha(p);r['post_bytes']=p.stat().st_size;r['unchanged']=r['pre_sha256']==r['post_sha256'] and r['pre_bytes']==r['post_bytes']
        put(pd.DataFrame(inputs),'input_pre_post');put(pd.DataFrame(CHECKS),'qc_checks')
        if not all(r['unchanged'] for r in inputs):failed=True;log('RETURN input drift')
        (RUN/'logs/sealed_analysis.log').write_text((RUN/'logs/active.log').read_text())
    sys.exit(1 if failed else 0)
if __name__=='__main__':
    if '--fixture' in sys.argv:print(fixtures().to_string(index=False))
    else:main()
