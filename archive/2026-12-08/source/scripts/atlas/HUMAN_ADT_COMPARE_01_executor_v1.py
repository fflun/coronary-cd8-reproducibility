"""Frozen HUMAN-ADT-COMPARE-01 M0-M4. Local CSV only, deterministic, no inferential tests."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import json,hashlib,datetime,sys,time,traceback,ctypes,statistics,itertools
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01'
P=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2'
T=P/'collected/original/tables'
FEATURES=['CD8A.1','CD4.1','CD45RA','CD45RO','CCR7.1','SELL.1','IL7R.1','CD27.1','CD28.1','PDCD1.1','TIGIT.1','LAG3.1','HAVCR2.1','CTLA4.1','TNFRSF9.1','KLRD1.1','KLRF1.1','NCAM1.1','SLAMF6.1']
QC=[];PRE={};START=time.monotonic()
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024**2),b''):h.update(b)
    return h.hexdigest()
def read(p):return pd.read_csv(p,dtype=str,keep_default_na=False)
def tf(s):return s.str.lower().eq('true')
def csv(name,d):
    p=OUT/'tables'/(name+'.csv');assert not p.exists(),p;d.to_csv(p,index=False,na_rep='NA',encoding='utf-8')
def js(name,x):
    with (OUT/'logs'/(name+'.json')).open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
def check(ok,name,detail=''):
    QC.append(dict(check=name,passed=bool(ok),detail=str(detail)))
    if not ok:raise AssertionError(name+': '+str(detail))
def resource():
    class PM(ctypes.Structure):
        _fields_=[('cb',ctypes.c_ulong),('PageFaultCount',ctypes.c_ulong)]+[(k,ctypes.c_size_t) for k in ['PeakWorkingSetSize','WorkingSetSize','QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage','QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage']]
    pm=PM();pm.cb=ctypes.sizeof(pm);handle=ctypes.windll.kernel32.GetCurrentProcess()
    ok=ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(handle),ctypes.byref(pm),pm.cb)
    check(bool(ok),'memory_observation_available')
    check(max(pm.PeakWorkingSetSize,pm.PeakPagefileUsage)<2*1024**3,'memory_budget2GiB')
    return dict(utc=utc(),rss=pm.WorkingSetSize,peak_rss=pm.PeakWorkingSetSize,peak_commit=pm.PeakPagefileUsage,budget=2*1024**3,hard_limit=False,workers=1,internal_threads=1)
def stage(name):
    info=resource();print(name,utc(),flush=True)
    with (OUT/'logs/execution.jsonl').open('a',encoding='utf-8') as f:f.write(json.dumps(dict(stage=name,**info))+'\n')
def bind(p,expected=None):
    p=Path(p);p=p if p.is_absolute() else ROOT/p
    a=dict(path=p.relative_to(ROOT).as_posix(),bytes=p.stat().st_size,sha256=sha(p))
    if expected:check(a['bytes']==expected['bytes'] and a['sha256']==expected['sha256'],'frozen_hash_'+a['path'])
    PRE[a['path']]=a
def aggregate(effects):
    rows=[]
    for keys,g in effects.groupby(['view','comparison','unit_id','marker'],sort=True):
        valid=g[g.d.notna()];refs=set(';'.join(valid.reference_ids).split(';'))-{''}
        rows.append(dict(view=keys[0],comparison=keys[1],dataset='GSE314596',unit_id=keys[2],marker=keys[3],candidate_requested=len(g),candidate_effect_n=len(valid),reference_unique_n=len(refs),unit_effect=valid.d.median() if len(valid) else np.nan,case_status='NOT_EVALUABLE' if not len(valid) else 'CASE_ONLY' if len(valid)==1 or len(refs)==1 else 'MULTICELL_DESCRIPTIVE',NA_reason='NO_SAME_UNIT_CLUSTER_REFERENCE_OR_VALUE' if not len(valid) else 'NA'))
    return pd.DataFrame(rows)
def summarize(units,effects):
    rows=[]
    for keys,g in units.groupby(['view','comparison','marker']):
        good=g.unit_effect.dropna();e=effects[(effects.view==keys[0])&(effects.comparison==keys[1])&(effects.marker==keys[2])];valid=e[e.d.notna()]
        rows.append(dict(view=keys[0],comparison=keys[1],marker=keys[2],dataset='GSE314596',candidate_requested=e.barcode.nunique(),candidate_n=valid.barcode.nunique(),reference_n=len(set(';'.join(valid.reference_ids).split(';'))-{''}),units_requested=len(g),units_n=len(good),median=good.median(),q25=good.quantile(.25),q75=good.quantile(.75),minimum=good.min(),maximum=good.max(),positive_units=int((good>0).sum()),negative_units=int((good<0).sum()),zero_units=int((good==0).sum()),case_only_units=int((g.case_status=='CASE_ONLY').sum()),scale='original_ADT_data_CLR_margin2',estimand='median_of_unit_median_of_candidate_difference; equal unit weight'))
    return pd.DataFrame(rows)
def main():
    check(not OUT.exists() or not any(OUT.iterdir()),'new_run01_empty')
    for d in ['tables','figures','logs']:(OUT/d).mkdir(parents=True,exist_ok=True)
    js('start',dict(utc=utc(),pid=os.getpid(),python=sys.version,argv=sys.argv,SSH=0,RDS_reads=0,new_extraction=0,random_operations=0))
    freeze=read if False else json.loads((ROOT/'results/tables/HUMAN-ADT-COMPARE-01_design_freeze_v1.json').read_text())
    for a in freeze['artifacts']:
        bind(a['path'],None if a['path']=='STATUS.md' else a)
    for a in json.loads((ROOT/'results/tables/HUMAN-ADT-COMPARE-01_reference_review_freeze_v1.json').read_text())['artifacts']:bind(a['path'],a)
    for a in json.loads((P/'manifest_complete.json').read_text())['artifacts']:bind(a['path'],a)
    for name in ['reports/tasks/HUMAN-ADT-COMPARE-01_execution_authorization_v1.md','results/tables/HUMAN-ADT-COMPARE-01_design_freeze_v1.json','results/tables/HUMAN-ADT-COMPARE-01_reference_review_freeze_v1.json']:bind(name)
    bind(Path(__file__).resolve());js('input_pre',list(PRE.values()))
    check(sha(ROOT/'reports/tasks/HUMAN-ADT-COMPARE-01_executor_task_v1.md')=='98241eff149c97a115cd414642c34047bfeff8833e2278e3a3be40ba49d58ddd','taskbook_exact_hash')
    roles=read(ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv').set_index('barcode',drop=False)
    q=read(ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/query_membership_prelock.csv').set_index('barcode',drop=False)
    pair=read(ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run01/tables/frozen_pair_trace_prelock.csv')
    x=read(T/'exact_cell_crosswalk.csv').set_index('barcode',drop=False)
    check(len(roles)==16323 and roles.index.is_unique and tf(roles.candidate_full127).sum()==127 and tf(roles.supporting473).sum()==473,'atlas_membership16323_127_473')
    eligible=tf(roles.eligible)&~tf(roles.candidate_full127)&~tf(roles.supporting473)
    check(eligible.sum()==15723,'eligible15723')
    check(len(q)==11265 and q.index.is_unique and set(q.index)==set(x.index),'query11265_crosswalk_unique')
    for key,n in [('candidate_full127',127),('primary126',126),('unmatched1',1),('fixed_reference630',630)]:check(tf(q[key]).sum()==n,'query_'+key)
    check(len(pair)==630 and pair.barcode.is_unique and pair.pairing_candidate_barcode.nunique()==126,'original630_126_pairs')
    check(q.loc[tf(q.primary126),'stratum_id'].nunique()==60,'original_strata60')
    frames={};wide={}
    for kind in ['data','counts']:
        z=read(T/f'protein_{kind}_long.csv');check(len(z)==214035 and not z.duplicated(['barcode','source_feature','layer_kind']).any(),'unique_value_keys_'+kind)
        check(set(z.source_feature)==set(FEATURES) and set(z.barcode)==set(q.index),'fixed19_query_value_scope_'+kind)
        z['value']=pd.to_numeric(z.value.replace('NA',np.nan),errors='raise');finite=np.isfinite(z.value);obs=z.availability_status.isin(['OBSERVED_ZERO','OBSERVED_NONZERO'])
        check((finite==obs).all() and z.loc[~obs,'value'].isna().all(),'NA_finite_'+kind)
        check(z.loc[z.availability_status=='OBSERVED_ZERO','value'].eq(0).all(),'observed_zero_'+kind)
        if kind=='counts':check((z.loc[obs,'value']>=0).all() and (z.loc[obs,'value']%1==0).all(),'counts_scale')
        frames[kind]=z;wide[kind]=z.pivot(index='barcode',columns='source_feature',values='value')[FEATURES]
    measurable=set(wide['data'].index[wide['data'].notna().all(axis=1)])
    check(measurable==set(x.index[tf(x.source_cell_hit)]),'7149_exact_finite_cells')
    check(len(measurable & set(q.index[tf(q.candidate_full127)]))==101,'candidate101_available')
    pp=pair[pair.barcode.isin(measurable)&pair.pairing_candidate_barcode.isin(measurable)].copy();p99=sorted(set(pp.pairing_candidate_barcode));units=sorted(set(roles.loc[p99,'unit_id']))
    check((len(pp),len(p99),len(units))==(422,99,19),'P99_422_19')
    check(set(pp.barcode)<=set(roles.index[eligible]),'primary_reference_excludes127473')
    for row in pp.itertuples():
        c=roles.loc[row.pairing_candidate_barcode];r=roles.loc[row.barcode]
        check(all(c[k]==r[k] for k in ['dataset','unit_id','cluster']),'pair_stratum_'+row.barcode)
    full5=sorted(pp.groupby('pairing_candidate_barcode').size().loc[lambda s:s==5].index);check(len(full5)==56,'complete5_candidates56')
    refs={k:set(roles.index[eligible&tf(roles[k])]) & measurable for k in ['N','M','A']}
    for k,n in [('N',447),('M',1550),('A',5047)]:check(len(refs[k])==n,'full_mapped_'+k)
    trace=[];cohortsets={};unitrefs={}
    for cmp in ['P','N','M','A']:
        for candidate in p99:
            c=roles.loc[candidate]
            ids=sorted(pp.loc[pp.pairing_candidate_barcode==candidate,'barcode']) if cmp=='P' else sorted(r for r in refs[cmp] if roles.loc[r,'dataset']==c.dataset and roles.loc[r,'unit_id']==c.unit_id)
            unitrefs[(cmp,candidate)]=ids
            for ref in ids:trace.append(dict(comparison=cmp,barcode=candidate,reference_barcode=ref,dataset=c.dataset,unit_id=c.unit_id,candidate_cluster=c.cluster,reference_cluster=roles.loc[ref,'cluster']))
        ok=[c for c in p99 if unitrefs[(cmp,c)]];rr=set(itertools.chain.from_iterable(unitrefs[(cmp,c)] for c in ok));nu=len(set(roles.loc[ok,'unit_id']))
        actual=(len(ok),len(rr),nu);expected={'P':(99,422,19),'N':(98,335,18),'M':(99,1299,19),'A':(99,3943,19)}[cmp]
        check(actual==expected,'M0_denominator_'+cmp,actual);cohortsets[cmp]=dict(candidate_n=len(ok),reference_n=len(rr),units_n=nu)
    csv('reference_trace',pd.DataFrame(trace));csv('P99_membership',q.loc[p99].reset_index(drop=True));csv('primary_pair_trace',pp)
    csv('full101_distribution_membership',q.loc[sorted(measurable & set(q.index[tf(q.candidate_full127)]))].assign(in_P99=lambda d:d.index.isin(p99)).reset_index(drop=True))
    csv('M0_denominators',pd.DataFrame([dict(comparison=k,**v) for k,v in cohortsets.items()]))
    overlap=[];composition=[]
    for unit in units:
        ur=set(roles.index[roles.unit_id==unit]);sets={k:refs[k]&ur for k in refs}
        for a,b in [('N','M'),('N','A'),('M','A')]:overlap.append(dict(unit_id=unit,role_a=a,role_b=b,overlap_n=len(sets[a]&sets[b]),barcodes=';'.join(sorted(sets[a]&sets[b]))))
        for k in ['P99','P','N','M','A']:
            ids=(set(p99) if k=='P99' else set(pp.barcode) if k=='P' else refs[k])&ur
            for cluster,g in roles.loc[sorted(ids)].groupby('cluster'):composition.append(dict(unit_id=unit,population=k,cluster=cluster,cells=len(g)))
    csv('role_overlaps',pd.DataFrame(overlap));csv('cluster_composition',pd.DataFrame(composition))
    prog=read(ROOT/'results/tables/atlas_CD8_B1_function01_program_definitions.csv');check(prog.program.nunique()==12,'RNA_program_union12')
    deps=[]
    for f in FEATURES:
        gene='PTPRC' if f in ['CD45RA','CD45RO'] else f.removesuffix('.1');linked=gene in set(prog.marker)
        deps.append(dict(marker=f,mapped_gene=gene,RNA_SELECTION_LINKED=linked,PROTEIN_FEATURE_LEVEL_DISTINCT=True,SAME_COHORT_MODALITY=True,programs=';'.join(sorted(set(prog.loc[prog.marker==gene,'program']))),isoform_caveat='CD45RA_RO_not_equivalent_to_gene_level_PTPRC' if gene=='PTPRC' else 'NA',independent_identity_validation=False,primary_scale='existing_CLR_margin2',counts_role='observed_scale_context_only'))
    csv('marker_definition_dependency',pd.DataFrame(deps));stage('M0 COMPLETE')
    effects=[]
    for view,cmps,candidates in [('main',['P','N','M','A'],p99),('full5',['P'],full5),('same_cluster',['N','M','A'],p99)]:
        for cmp in cmps:
            for c in candidates:
                rids=unitrefs[(cmp,c)]
                if view=='same_cluster':rids=[r for r in rids if roles.loc[r,'cluster']==roles.loc[c,'cluster']]
                for f in FEATURES:
                    actual=[r for r in rids if pd.notna(wide['data'].at[r,f])];cv=wide['data'].at[c,f];rv=wide['data'].loc[actual,f].median() if actual else np.nan
                    effects.append(dict(view=view,comparison=cmp,barcode=c,dataset='GSE314596',unit_id=roles.loc[c,'unit_id'],cluster=roles.loc[c,'cluster'],marker=f,candidate_CLR=cv,reference_CLR_median=rv,d=cv-rv,candidate_weight=1,reference_requested_n=len(rids),reference_finite_n=len(actual),reference_ids=';'.join(actual),NA_reason='NO_SAME_CLUSTER_REFERENCE' if not actual and view=='same_cluster' else 'NO_SAME_UNIT_REFERENCE' if not actual else 'NA'))
    effects=pd.DataFrame(effects);csv('candidate_marker_effects',effects)
    unit=aggregate(effects);summary=summarize(unit,effects);csv('unit_effects',unit);csv('cohort_summary',summary)
    check(not effects.duplicated(['view','comparison','barcode','marker']).any(),'candidate_once_each_view')
    check(effects.loc[(effects.comparison=='N')&(effects.unit_id=='sample35'),'d'].isna().all(),'sample35_N_remains_NA')
    stage('M1 M2 M4 base estimates COMPLETE')
    loo=[]
    for keys,g in unit.groupby(['view','comparison','marker']):
        original=g.unit_effect.median()
        for omitted in g.unit_id:
            rem=g[g.unit_id!=omitted].unit_effect.dropna();med=rem.median()
            loo.append(dict(view=keys[0],comparison=keys[1],marker=keys[2],omitted_unit=omitted,remaining_units=len(rem),median=med,original_median=original,direction_changed=bool(np.sign(med)!=np.sign(original)) if pd.notna(med) and pd.notna(original) else 'NA',meaning='leave_one_working_unit_out_not_independent_replication'))
    loo=pd.DataFrame(loo);csv('leave_one_unit_out',loo)
    dep=[]
    for f in FEATURES:
        base=summary[(summary.view=='main')&(summary.marker==f)];allv=summary[summary.marker==f]
        dep.append(dict(marker=f,main_comparator_signs=';'.join(f'{a.comparison}:{np.sign(a.median)}' for a in base.itertuples()),reference_direction_differs=base['median'].map(np.sign).nunique()>1,predefined_view_signs=';'.join(f'{a.view}/{a.comparison}:{np.sign(a.median)}' for a in allv.itertuples()),full5_changed=bool(np.sign(allv[(allv.view=='full5')]['median'].iloc[0])!=np.sign(base[base.comparison=='P']['median'].iloc[0])),any_LOO_direction_change=bool(loo.loc[loo.marker==f,'direction_changed'].eq(True).any())))
    csv('reference_sensitivity_dependence',pd.DataFrame(dep))
    # M3: keep actual same-cell values and roles; full101 context explicitly separate.
    used=set(p99)|set(pp.barcode)
    for cmp in ['N','M','A']:
        for c in p99:used.update(unitrefs[(cmp,c)])
    full101=measurable&set(q.index[tf(q.candidate_full127)]);used.update(full101)
    joint=[]
    for kind,z in frames.items():
        zz=z[z.barcode.isin(used)].copy();zz['in_P99']=zz.barcode.isin(p99);zz['full101_context_only']=zz.barcode.isin(full101-set(p99));zz['fixed_primary_ref']=zz.barcode.isin(set(pp.barcode))
        for k in ['N','M','A']:zz['eligible_'+k+'_reference']=zz.barcode.isin(refs[k])
        joint.append(zz)
    csv('same_cell_combination_values',pd.concat(joint,ignore_index=True))
    context=[]
    for cmp in ['P','N','M','A']:
        for u in units:
            cs=[c for c in p99 if roles.loc[c,'unit_id']==u and unitrefs[(cmp,c)]];rr=sorted(set(itertools.chain.from_iterable(unitrefs[(cmp,c)] for c in cs)))
            for f in FEATURES:
                for kind in ['counts','data']:
                    cv=wide[kind].loc[cs,f];rv=wide[kind].loc[rr,f]
                    for pop,val in [('candidate',cv),('reference',rv)]:
                        context.append(dict(comparison=cmp,unit_id=u,marker=f,layer=kind,population=pop,n=len(val),median=val.median(),q25=val.quantile(.25),q75=val.quantile(.75),minimum=val.min(),maximum=val.max(),observed_zero_n=int(val.eq(0).sum()),context='pooled_cell_observed_distribution_NOT_primary_effect'))
    context=pd.DataFrame(context);csv('observed_scale_distributions',context)
    scale=[]
    for keys,g in context.groupby(['comparison','unit_id','marker']):
        order={}
        for layer in ['counts','data']:
            gl=g[g.layer==layer].set_index('population')['median'];order[layer]=np.sign(gl['candidate']-gl['reference'])
        scale.append(dict(comparison=keys[0],unit_id=keys[1],marker=keys[2],counts_pooled_median_order=order['counts'],CLR_pooled_median_order=order['data'],ordering_differs=order['counts']!=order['data'] if all(pd.notna(v) for v in order.values()) else 'NA',meaning='scale_context_not_alternative_primary_effect'))
    csv('counts_CLR_ordering_context',pd.DataFrame(scale))
    stage('M3 M4 COMPLETE')
    # Independent scalar median audit of every candidate row and unit/cohort row.
    for row in effects.itertuples():
        rr=row.reference_ids.split(';') if row.reference_ids else []
        manual=float(wide['data'].at[row.barcode,row.marker])-statistics.median(float(wide['data'].at[r,row.marker]) for r in rr) if rr else np.nan
        check((np.isnan(manual) and np.isnan(row.d)) or np.isclose(manual,row.d,rtol=1e-13,atol=1e-15),'scalar_candidate_effect',f'{row.view}/{row.comparison}/{row.barcode}/{row.marker}')
    for row in unit.itertuples():
        vals=effects[(effects.view==row.view)&(effects.comparison==row.comparison)&(effects.unit_id==row.unit_id)&(effects.marker==row.marker)].d.dropna().tolist()
        manual=statistics.median(vals) if vals else np.nan
        check((not vals and pd.isna(row.unit_effect)) or np.isclose(manual,row.unit_effect,rtol=1e-13,atol=1e-15),'unit_equal_weight_median',f'{row.view}/{row.comparison}/{row.unit_id}/{row.marker}')
    for row in summary.itertuples():
        vals=unit[(unit.view==row.view)&(unit.comparison==row.comparison)&(unit.marker==row.marker)].unit_effect.dropna().tolist();manual=statistics.median(vals) if vals else np.nan
        check((not vals and pd.isna(row.median)) or np.isclose(manual,row.median,rtol=1e-13,atol=1e-15),'cohort_equal_unit_median',f'{row.view}/{row.comparison}/{row.marker}')
    csv('technical_QC',pd.DataFrame(QC));post=[]
    for a in PRE.values():
        p=ROOT/a['path'];post.append(dict(**a,post_sha256=sha(p),unchanged=sha(p)==a['sha256'] and p.stat().st_size==a['bytes']))
    check(all(a['unchanged'] for a in post),'input_post_unchanged');js('input_post',post)
    js('analysis_complete',dict(status='M0_M4_COMPLETE_M5_AND_FIGURE_QA_PENDING',utc=utc(),candidate_rows=len(effects),unit_rows=len(unit),summary_rows=len(summary),LOO_rows=len(loo),QC_checks=len(QC),full5_units=len(set(roles.loc[full5,'unit_id'])),resource=resource(),seconds=time.monotonic()-START))
if __name__=='__main__':
    try:main()
    except Exception:
        if (OUT/'logs').exists():
            (OUT/'logs/error.log').write_text(traceback.format_exc(),encoding='utf-8');pd.DataFrame(QC).to_csv(OUT/'logs/failed_QC.csv',index=False)
        raise
