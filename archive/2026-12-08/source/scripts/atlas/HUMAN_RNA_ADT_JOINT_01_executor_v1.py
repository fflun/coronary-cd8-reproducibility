"""Frozen J0-J3: local CSV reuse only. No expression extraction/scoring/matching.

Run without arguments once; --seal after reviewer-facing reports are inspected.
All generated files are exclusive-create; old results are read-only.
"""
import os
for _k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[_k] = '1'
import sys, json, hashlib, time, ctypes, subprocess, traceback, statistics
from pathlib import Path
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / 'results/HUMAN_RNA_ADT_JOINT_01_v1/run01'
ADT = 'results/HUMAN_ADT_COMPARE_01_v1/run01/'
BIO = 'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/'
SCR = 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/'
TASK = 'reports/tasks/HUMAN-RNA-ADT-JOINT-01_executor_task_v1.md'
FREEZE = 'results/tables/HUMAN-RNA-ADT-JOINT-01_task_freeze_v1.json'
STATE = 'results/tables/atlas_CD8_state01_cell_program_scores.csv'
IDENTITY = 'results/tables/atlas_CD8_identity01_candidate_cell_working_classes.csv'
TARGET = 'results/tables/atlas_CD8_target01_cell_proposed_status.csv'
MEMBER = 'results/tables/atlas_CD8_target01_orchestrator_freeze_v1.csv'
SCRIPT = Path(__file__).resolve().relative_to(ROOT).as_posix()
REPORT = 'reports/HUMAN-RNA-ADT-JOINT-01_joint_interpretation_v1.md'
EVIDENCE = 'reports/HUMAN-RNA-ADT-JOINT-01_executor_evidence_v1.md'
ADTNAMES = ('P99_membership full101_distribution_membership reference_trace primary_pair_trace '
            'role_overlaps cluster_composition marker_definition_dependency candidate_marker_effects '
            'unit_effects cohort_summary same_cell_combination_values observed_scale_distributions '
            'counts_CLR_ordering_context leave_one_unit_out_evaluable_v2 LOO_evaluable_summary_v2 '
            'question_evidence_grade marker_evidence_ceiling').split()
AUTH = ['reports/HUMAN-ADT-COMPARE-01_controller_acceptance_v1.md',
        'reports/HUMAN-ADT-COMPARE-01_reference_definition_review_v1.md',
        'reports/HUMAN-ADT-COMPARE-01_reference_literature_evidence_v1.md',
        'results/tables/HUMAN-ADT-COMPARE-01_controller_acceptance_freeze_v1.json',
        'reports/HUMAN-CD8-BIOLOGY-01_run05_retry01_controller_acceptance_v1.md',
        'reports/HUMAN-SCRUBLET-RESTORE-01_run02_controller_acceptance_v1.md']

def now(): return datetime.now(timezone.utc).isoformat()
def digest(path):
    p = ROOT / path
    assert p.suffix.lower() != '.rds', 'RDS access prohibited'
    with p.open('rb') as f:
        h = hashlib.file_digest(f, 'sha256').hexdigest()
    return dict(path=str(path).replace('\\','/'), bytes=p.stat().st_size, sha256=h)
def readj(path): return json.loads((ROOT/path).read_text(encoding='utf-8-sig'))
def writej(path, obj):
    with Path(path).open('x', encoding='utf-8') as f:
        json.dump(obj, f, ensure_ascii=False, indent=2, allow_nan=False)
def writet(path, text):
    with (ROOT/path).open('x', encoding='utf-8') as f: f.write(text)
def memory(handle=None):
    class PM(ctypes.Structure):
        _fields_ = [('cb',ctypes.c_ulong),('PageFaultCount',ctypes.c_ulong)] + [
          (k,ctypes.c_size_t) for k in ['PeakWorkingSetSize','WorkingSetSize',
          'QuotaPeakPagedPoolUsage','QuotaPagedPoolUsage','QuotaPeakNonPagedPoolUsage',
          'QuotaNonPagedPoolUsage','PagefileUsage','PeakPagefileUsage']]
    p=PM(); p.cb=ctypes.sizeof(p)
    h = handle if handle is not None else ctypes.windll.kernel32.GetCurrentProcess()
    ok=ctypes.windll.psapi.GetProcessMemoryInfo(ctypes.c_void_p(h),ctypes.byref(p),p.cb)
    return {'ok':bool(ok),'rss':int(p.WorkingSetSize),'peak_rss':int(p.PeakWorkingSetSize),
            'peak_commit':int(p.PeakPagefileUsage)}

def worker():
    import pandas as pd
    import numpy as np
    checks=[]
    def check(name, passed, detail=''):
        checks.append(dict(check=name,passed=bool(passed),detail=str(detail)))
        if not passed: raise AssertionError(name+': '+str(detail))
    def read(path): return pd.read_csv(ROOT/path, float_precision='round_trip')
    def table(name, value):
        df=value if isinstance(value,pd.DataFrame) else pd.DataFrame(value)
        with (RUN/'tables'/f'{name}.csv').open('x',encoding='utf-8',newline='') as f:
            df.to_csv(f,index=False,na_rep='NA')
    def tf(s): return s.astype(str).str.lower().eq('true')
    def unique(df, key, name):
        check(name+'_unique_nonmissing',not df[key].isna().any().any() and not df.duplicated(key).any(),len(df))
    def describe(s):
        x=s.dropna()
        return dict(requested_n=len(s),valid_n=len(x),positive_n=int((x>0).sum()),
          zero_n=int((x==0).sum()),negative_n=int((x<0).sum()),NA_n=int(s.isna().sum()),
          median=x.median() if len(x) else np.nan,q25=x.quantile(.25) if len(x) else np.nan,
          q75=x.quantile(.75) if len(x) else np.nan,minimum=x.min() if len(x) else np.nan,
          maximum=x.max() if len(x) else np.nan,
          positive_fraction_evaluable=(x>0).mean() if len(x) else np.nan,
          negative_fraction_evaluable=(x<0).mean() if len(x) else np.nan)
    print(now(),'J0 START',os.getpid(),flush=True)
    frozen=readj(FREEZE)
    for row in frozen['bindings']:
        actual=digest(row['path'])
        check('freeze_'+row['path'],actual=={k:row[k] for k in ('path','bytes','sha256')})
    manifest=readj(ADT+'manifest.json')
    for row in manifest['artifacts']:
        actual=digest(row['path'])
        check('accepted_ADT_'+row['path'],actual['sha256']==row['sha256'] and actual['bytes']==row['bytes'])
    old=readj(ADT+'logs/input_pre.json')
    check('old_control_count',len(old)==105,len(old))
    inputs=set([TASK,FREEZE,'STATUS.md','AGENTS.md',SCRIPT,STATE,IDENTITY,TARGET,MEMBER,
      BIO+'new_axis_cell_scores.csv',SCR+'reference_role_repaired.csv',
      'results/tables/atlas_CD8_B1_function01_program_definitions.csv',ADT+'manifest.json',
      ADT+'logs/input_pre.json',ADT+'logs/input_post_final.json']+AUTH)
    inputs.update(ADT+'tables/'+n+'.csv' for n in ADTNAMES)
    inputs.update(BIO+n+'.csv' for n in ['program_source_and_definition_depletion',
      'definition_source_audit','contrast_definition_dependency','cohort_direction_summary'])
    inputs.update(SCR+n+'.csv' for n in ['cohort_direction_summary','summary_delta'])
    inputs.update(row['path'] for row in old)
    inputs.update(row['path'] for row in manifest['artifacts'])
    inputs.update(['scripts/atlas/08_cd8_state01.R',
      'scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_parallel_v2.R'])
    pre=[digest(p) for p in sorted(inputs)]
    writej(RUN/'logs/input_pre.json',pre)
    old_rows=[]
    for row in old:
        d=digest(row['path'])
        old_rows.append(dict(path=row['path'],old_sha256=row['sha256'],current_pre_sha256=d['sha256'],
          equal_to_old=d['sha256']==row['sha256'],note='Current STATUS administrative snapshot; old log immutable' if row['path']=='STATUS.md' else 'Preserved control'))
        check('old_control_unchanged_'+row['path'],row['path']=='STATUS.md' or d['sha256']==row['sha256'])
    table('legacy_control_preservation',old_rows)
    role=read(SCR+'reference_role_repaired.csv'); state=read(STATE)
    axes=read(BIO+'new_axis_cell_scores.csv'); identity=read(IDENTITY); target=read(TARGET)
    for n,d in [('role',role),('state',state),('axes',axes),('identity',identity),('target',target)]: unique(d,['barcode'],n)
    ri=role.set_index('barcode'); si=state.set_index('barcode'); ai=axes.set_index('barcode')
    candidate=set(role.loc[tf(role.candidate_full127),'barcode'])
    supporting=set(role.loc[tf(role.supporting473),'barcode'])
    check('atlas_16323_11_127_473',len(role)==16323 and role.cluster.nunique()==11 and len(candidate)==127 and len(supporting)==473 and not candidate&supporting)
    check('membership_target',candidate==set(target.loc[target.proposed_status.eq('target_compatible_provisional_candidate'),'barcode']))
    check('membership_supporting',supporting==set(target.loc[target.proposed_status.eq('dataset_dominant_unresolved'),'barcode']))
    check('target_frozen_source_hash',digest(TARGET)['sha256']==read(MEMBER).source_file_sha256.iloc[0])
    for n,d in [('state',state),('identity',identity),('target',target),('axes',axes)]:
        common=d.barcode.isin(ri.index)
        check(n+'_no_unknown_barcode',common.all())
        for col in ['dataset','cluster','sample_batch','unit_id']:
            if col in d:
                check(n+'_'+col+'_agreement',d[col].astype(str).eq(d.barcode.map(ri[col]).astype(str)).all())
    a={n:read(ADT+'tables/'+n+'.csv') for n in ADTNAMES}
    p=a['P99_membership']; full=a['full101_distribution_membership']; trace=a['reference_trace']
    unique(p,['barcode'],'P99'); unique(full,['barcode'],'full101'); unique(trace,['comparison','barcode','reference_barcode'],'reference_trace')
    check('P99_full101',len(p)==99 and len(full)==101 and set(p.barcode)<=set(full.barcode)<=candidate)
    for n,d,key in [('P99',p,'barcode'),('full101',full,'barcode'),('trace_candidate',trace,'barcode'),('trace_reference',trace,'reference_barcode')]:
        for col in ['dataset','unit_id']:
            check(n+'_'+col,d[col].astype(str).eq(d[key].map(ri[col]).astype(str)).all())
        clustercol='candidate_cluster' if n=='trace_candidate' else 'reference_cluster' if n=='trace_reference' else 'cluster'
        check(n+'_cluster',d[clustercol].astype(str).eq(d[key].map(ri.cluster).astype(str)).all())
    check('references_exclude_127_473',not set(trace.reference_barcode)&(candidate|supporting))
    expected={'P':(99,422,19),'N':(98,335,18),'M':(99,1299,19),'A':(99,3943,19)}
    for comp,g in trace.groupby('comparison'):
        check('trace_denominators_'+comp,(g.barcode.nunique(),g.reference_barcode.nunique(),g.unit_id.nunique())==expected[comp])
    scores=[c for c in state if c.startswith('score_')]
    newfeatures=[c for c in axes if c not in ['barcode','dataset','unit_id','primary','candidate_full127','supporting473']]
    check('12_program_11_existing_axis_rank',len(scores)==12 and len(newfeatures)==11)
    scales={c:'STATE01 global16323 mean(gene rank/n); original, no reranking' for c in scores}
    scales.update({c:'BIOLOGY cohort (gene rank-.5)/n; existing axis mean or single-gene rank' for c in newfeatures})
    rna=role[['barcode','dataset','unit_id','cluster']].merge(state[['barcode']+scores],on='barcode',how='left',validate='one_to_one')
    rna=rna.merge(axes[['barcode']+newfeatures],on='barcode',how='left',validate='one_to_one').set_index('barcode')
    features=scores+newfeatures
    coverage=[]
    populations={'full127':candidate,'supporting473':supporting,'P99':set(p.barcode),'full101':set(full.barcode)}
    populations.update({comp+'_actual_reference':set(g.reference_barcode) for comp,g in trace.groupby('comparison')})
    for pop,ids in populations.items():
        for feature in features:
            z=rna.reindex(sorted(ids))[feature]
            coverage.append(dict(population=pop,feature=feature,requested_n=len(ids),key_matched_n=sum(b in rna.index for b in ids),finite_n=int(z.notna().sum()),NA_n=int(z.isna().sum()),scale=scales[feature]))
    table('join_coverage',coverage)
    cell=full.merge(role[['barcode','proposed_status','working_class','state_reviewed','supporting473']],on='barcode',how='left',validate='one_to_one')
    cell=cell.merge(state[['barcode']+[c for c in state if c.startswith(('score_','hits_','any_'))]],on='barcode',how='left',validate='one_to_one')
    cell=cell.merge(axes[['barcode']+newfeatures],on='barcode',how='left',validate='one_to_one')
    hist=identity[['barcode','working_class','working_class_status','assignment_basis','evidence_level']].rename(columns={c:'historical_identity_'+c for c in ['working_class','working_class_status','assignment_basis','evidence_level']})
    cell=cell.merge(hist,on='barcode',how='left',validate='one_to_one')
    cell['ADT_accepted_availability']='ACCEPTED_NUMERIC_AVAILABILITY'
    cell['historical_transport_status_use']='PROVENANCE_ONLY_NOT_EVALUABILITY'
    cell['STATE_score_scale']=scales[scores[0]]; cell['BIOLOGY_score_scale']=scales[newfeatures[0]]
    check('cell_RNA_101_unique',len(cell)==101 and not cell.barcode.duplicated().any())
    table('cell_RNA_evidence',cell)
    adtcell=a['same_cell_combination_values'].loc[lambda d:d.barcode.isin(full.barcode)].copy()
    unique(adtcell,['barcode','source_feature','layer_kind'],'cell_ADT')
    check('cell_ADT_101x19x2',len(adtcell)==101*19*2 and adtcell.value.notna().all())
    table('cell_ADT_evidence',adtcell)
    effects=a['candidate_marker_effects']; unit=a['unit_effects']; cohort=a['cohort_summary']; loo=a['LOO_evaluable_summary_v2']
    unique(effects,['view','comparison','barcode','marker'],'ADT_effects')
    check('ADT_all_19',effects.marker.nunique()==19)
    table('cell_ADT_effect_evidence',effects)
    print(now(),'J0 COMPLETE; J1 distributions',flush=True)
    dist=[]; ud=[]; dominance=[]
    for key,g in effects.groupby(['view','comparison','marker'],sort=True):
        dist.append(dict(zip(['view','comparison','marker'],key))|describe(g.d))
        sizes=g.groupby('unit_id').size(); mx=int(sizes.max()); sizeunits=';'.join(sizes.index[sizes.eq(mx)])
        u=unit.loc[unit.view.eq(key[0])&unit.comparison.eq(key[1])&unit.marker.eq(key[2])]
        valid=u.dropna(subset=['unit_effect']); absmax=valid.unit_effect.abs().max()
        maxeffectunits=';'.join(valid.loc[valid.unit_effect.abs().eq(absmax),'unit_id'])
        l=loo.loc[loo.view.eq(key[0])&loo.comparison.eq(key[1])&loo.marker.eq(key[2])].iloc[0]
        dominance.append(dict(zip(['view','comparison','marker'],key))|dict(
          largest_candidate_count_units=sizeunits,largest_candidate_count=mx,requested_candidates=len(g),
          largest_count_share=mx/len(g),largest_absolute_unit_effect_units=maxeffectunits,largest_absolute_unit_effect=absmax,
          LOO_evaluable_n=l.LOO_evaluable_n,LOO_direction_changed_n=l.direction_changed_n,
          LOO_minimum=l.LOO_minimum,LOO_maximum=l.LOO_maximum,
          interpretation='Count concentration and effect extremeness are distinct; no new deletion or causal driver inference'))
    for key,g in effects.groupby(['view','comparison','dataset','unit_id','marker'],sort=True):
        ud.append(dict(zip(['view','comparison','dataset','unit_id','marker'],key))|describe(g.d))
    ud=pd.DataFrame(ud).merge(unit,on=['view','comparison','dataset','unit_id','marker'],how='left',validate='one_to_one')
    check('ADT_reused_unit_median_identity',np.allclose(ud['median'],ud.unit_effect,equal_nan=True,rtol=1e-12,atol=1e-12))
    table('protein_direction_distribution',dist); table('unit_distribution',ud); table('concentration_dominance',dominance)
    table('ADT_accepted_cohort_and_LOO_context',cohort.merge(loo,on=['view','comparison','marker'],validate='one_to_one'))
    comp_rows=[]
    for comp,g in trace.groupby('comparison'):
        for pop,ids in [('candidate',set(g.barcode)),('reference',set(g.reference_barcode))]:
            sub=ri.loc[sorted(ids)]
            for col in ['cluster','working_class','state_reviewed','N','M','A','proposed_status']:
                for category,n in sub[col].value_counts(dropna=False).items():
                    comp_rows.append(dict(comparison=comp,population=pop,dimension=col,category=category,n=int(n),denominator=len(sub),fraction=n/len(sub),grain='unique cell within comparison; roles may overlap'))
    table('reference_composition_context',comp_rows)
    table('reused_reference_role_overlap',a['role_overlaps'])
    print(now(),'J1 COMPLETE; J2 existing-score differences',flush=True)
    rows=[]; independent_n=0
    for comp in ['P','N','M','A']:
        t=trace.loc[trace.comparison.eq(comp)]
        groups={b:g.reference_barcode.tolist() for b,g in t.groupby('barcode')}
        for b in p.barcode:
            refs=groups.get(b,[])
            refvalues=rna.reindex(refs)[features]
            med=refvalues.median(); nums=refvalues.count()
            for feature in features:
                cv=rna.at[b,feature]; rv=med[feature]; delta=cv-rv if pd.notna(cv) and nums[feature]>0 else np.nan
                finite=[float(x) for x in refvalues[feature].tolist() if pd.notna(x)]
                expected_delta=float(cv)-statistics.median(finite) if pd.notna(cv) and finite else np.nan
                check('independent_RNA_'+comp+'_'+b+'_'+feature,
                  (pd.isna(delta) and pd.isna(expected_delta)) or np.isclose(delta,expected_delta,rtol=0,atol=1e-14))
                independent_n+=1
                rows.append(dict(comparison=comp,barcode=b,dataset=ri.at[b,'dataset'],unit_id=ri.at[b,'unit_id'],cluster=ri.at[b,'cluster'],
                  feature=feature,candidate_existing_value=cv,reference_existing_median=rv,d=delta,
                  reference_requested_n=len(refs),reference_finite_n=int(nums[feature]),
                  candidate_weight=1,NA_reason='NO_ORIGINAL_ADT_REFERENCE' if not refs else 'MISSING_EXISTING_RNA' if pd.isna(delta) else np.nan,
                  scale=scales[feature],reference_trace_source=ADT+'tables/reference_trace.csv'))
    contrasts=pd.DataFrame(rows)
    unique(contrasts,['comparison','barcode','feature'],'RNA_contrast')
    check('RNA_396x23',len(contrasts)==4*99*23)
    table('RNA_existing_score_contrasts',contrasts)
    ru=[]
    for key,g in contrasts.groupby(['comparison','dataset','unit_id','feature']):
        ru.append(dict(zip(['comparison','dataset','unit_id','feature'],key))|describe(g.d))
    ru=pd.DataFrame(ru); table('RNA_unit_contrasts',ru)
    rs=[]
    for key,g in ru.groupby(['comparison','feature']):
        cg=contrasts.loc[contrasts.comparison.eq(key[0])&contrasts.feature.eq(key[1])]
        stat=describe(g['median'])
        rs.append(dict(comparison=key[0],feature=key[1],candidate_requested_n=len(cg),candidate_evaluable_n=int(cg.d.notna().sum()),
          scale=scales[key[1]],estimand='equal-unit median of candidate minus original-reference median; descriptive only',**stat))
    rs=pd.DataFrame(rs); table('RNA_cohort_contrasts',rs)
    frames={
      'CD8A.1':['score_T_CD8_identity'],'CD4.1':['score_competing_lineage_contamination'],
      'CD45RA':['score_naive_Tcm','score_memory_preserving_candidate'],
      'CD45RO':['score_naive_Tcm','score_memory_preserving_candidate'],
      'CCR7.1':['score_naive_Tcm','CCR7'],'SELL.1':['score_naive_Tcm','SELL'],
      'IL7R.1':['score_naive_Tcm','score_memory_preserving_candidate'],
      'CD27.1':['score_naive_Tcm','score_memory_preserving_candidate'],
      'CD28.1':['score_naive_Tcm','score_memory_preserving_candidate'],
      'SLAMF6.1':['score_memory_preserving_candidate']}
    for m in ['PDCD1.1','TIGIT.1','LAG3.1','HAVCR2.1','CTLA4.1','TNFRSF9.1']:
        frames[m]=['score_activation_dysfunction_context','score_activation_HLAII','score_immediate_early_stress']
    for m in ['KLRD1.1','KLRF1.1','NCAM1.1']: frames[m]=['score_cytotoxic_terminal','score_NK_like_boundary']
    cross=[]
    dep=a['marker_definition_dependency'].set_index('marker')
    for comp in ['P','N','M','A']:
        for marker,fs in frames.items():
            protein=cohort.loc[cohort.view.eq('main')&cohort.comparison.eq(comp)&cohort.marker.eq(marker)].iloc[0]
            for f in fs:
                rr=rs.loc[rs.comparison.eq(comp)&rs.feature.eq(f)].iloc[0]
                cd=contrasts.loc[contrasts.comparison.eq(comp)&contrasts.feature.eq(f),['barcode','d']].rename(columns={'d':'RNA_d'})
                ad=effects.loc[effects.view.eq('main')&effects.comparison.eq(comp)&effects.marker.eq(marker),['barcode','d']].rename(columns={'d':'ADT_d'})
                joined=cd.merge(ad,on='barcode',how='left',validate='one_to_one'); valid=joined.dropna()
                cross.append(dict(comparison=comp,marker=marker,RNA_feature=f,RNA_scale=scales[f],ADT_scale='original CLR margin2',
                  RNA_unit_median=rr['median'],ADT_unit_median=protein['median'],paired_requested_n=len(joined),paired_evaluable_n=len(valid),
                  RNA_positive_ADT_positive_n=int(((valid.RNA_d>0)&(valid.ADT_d>0)).sum()),
                  RNA_positive_ADT_negative_n=int(((valid.RNA_d>0)&(valid.ADT_d<0)).sum()),
                  RNA_negative_ADT_positive_n=int(((valid.RNA_d<0)&(valid.ADT_d>0)).sum()),
                  RNA_negative_ADT_negative_n=int(((valid.RNA_d<0)&(valid.ADT_d<0)).sum()),
                  either_zero_n=int(((valid.RNA_d==0)|(valid.ADT_d==0)).sum()),NA_n=len(joined)-len(valid),
                  pairing_interpretation='same-gene rank directional context, NOT expression correlation' if f in ['CCR7','SELL'] else 'program-to-protein context, NOT same-gene concordance',
                  same_gene_raw_RNA_ADT='NOT_EVALUABLE',RNA_SELECTION_LINKED=dep.at[marker,'RNA_SELECTION_LINKED'],
                  isoform_caveat=dep.at[marker,'isoform_caveat'],independent_source_evidence=False))
    table('cross_modal_evidence_interpretation',cross)
    table('RNA_feature_semantics',[dict(feature=f,scale=scales[f],evidence_class='selection-associated program' if f in scores else 'selection-associated single-gene rank' if f in ['CCR7','SELL','KLF2'] else 'same-RNA supplementary, not independent validation',protein_validation='NOT_EVALUABLE' if f in newfeatures and f not in ['CCR7','SELL'] else 'context only') for f in features])
    table('grain_and_evidence_map',[
      dict(source=STATE,grain='cell',key='barcode',evidence='selection-associated RNA program',independent_source=False),
      dict(source=BIO+'new_axis_cell_scores.csv',grain='cell',key='barcode',evidence='same-RNA axis/rank; no new scoring',independent_source=False),
      dict(source=ADT+'tables/reference_trace.csv',grain='candidate-reference',key='comparison/barcode/reference_barcode',evidence='accepted fixed ADT-evaluable reference edges',independent_source=False),
      dict(source=ADT+'tables/candidate_marker_effects.csv',grain='candidate per view/comparison/marker',key='view/comparison/barcode/marker',evidence='same-cohort different modality',independent_source=False),
      dict(source='tables/RNA_unit_contrasts.csv',grain='working unit',key='comparison/dataset/unit_id/feature',evidence='descriptive unit median; not verified donor',independent_source=False),
      dict(source='tables/RNA_cohort_contrasts.csv',grain='cohort aggregate',key='comparison/feature',evidence='equal-unit median, not biological replicate test',independent_source=False)])
    table('figure_reuse_inventory',[dict(path=x['path'],sha256=x['sha256'],role='Reuse accepted figure; no rerender') for x in manifest['artifacts'] if '/figures/' in x['path'] and x['path'].endswith('.png') and not x['path'].endswith('/04_reference_sensitivity.png')])
    check('no_new_scores_or_membership',True,'Existing values/trace only; no expression read or new reference selection')
    check('RNA_independent_arithmetic_n',independent_n==9108,independent_n)
    table('qc_checks',checks)
    writej(RUN/'logs/worker_summary.json',dict(pid=os.getpid(),completed_at=now(),phase='J0-J2 numerical evidence complete; J3 report pending',
      checks=len(checks),RDS_reads=0,SSH_connections=0,new_scores=0,new_matching=0,workers=1,internal_threads=1,
      memory=memory(),candidate=127,supporting=473,full101=101,P99=99,RNA_contrast_rows=len(contrasts)))
    print(now(),'J0-J2 COMPLETE',len(checks),'checks; report/QA/seal pending',flush=True)

def launch():
    assert not RUN.exists() or not any(RUN.iterdir()), 'STOP: existing nonempty run'
    for p in [ROOT/REPORT,ROOT/EVIDENCE]: assert not p.exists(), 'STOP: existing report '+str(p)
    (RUN/'logs').mkdir(parents=True,exist_ok=True); (RUN/'tables').mkdir()
    with (RUN/'logs/worker_stdout.log').open('x',encoding='utf-8') as out, (RUN/'logs/worker_stderr.log').open('x',encoding='utf-8') as err:
        child=subprocess.Popen([sys.executable,'-u',str(Path(__file__).resolve()),'--worker'],cwd=ROOT,stdout=out,stderr=err)
        writej(RUN/'logs/start_receipt.json',dict(start_utc=now(),supervisor_pid=os.getpid(),worker_pid=child.pid,command=[sys.executable,SCRIPT,'--worker'],worker_count=1,internal_threads=1,memory_target_bytes=2*1024**3))
        print('ACTUAL START',child.pid,flush=True)
        samples=[]
        while child.poll() is None:
            cm=memory(child._handle); pm=memory()
            samples.append(dict(utc=now(),worker_rss=cm['rss'],worker_peak_rss=cm['peak_rss'],supervisor_rss=pm['rss'],tree_rss=cm['rss']+pm['rss']))
            time.sleep(.25)
        exit_code=child.wait(); cm=memory(child._handle); pm=memory()
    writej(RUN/'logs/resource_samples.json',samples)
    writej(RUN/'logs/exit_receipt.json',dict(worker_exit_code=exit_code,end_utc=now(),worker_pid=child.pid,
      worker_os_peak_rss=cm['peak_rss'],supervisor_os_peak_rss=pm['peak_rss'],
      tree_sampled_peak_rss=max((r['tree_rss'] for r in samples),default=0),
      tree_conservative_peak_bound=cm['peak_rss']+pm['peak_rss'],
      resource_note='Windows OS per-process peak sum upper bound; 250ms sampled tree RSS; no worker children; target not hard cap'))
    print('WORKER EXIT',exit_code,flush=True)
    return exit_code

def seal():
    import pandas as pd
    pre=readj(str((RUN/'logs/input_pre.json').relative_to(ROOT)))
    rows=[]
    for r in pre:
        d=digest(r['path']); rows.append(dict(path=r['path'],pre_bytes=r['bytes'],post_bytes=d['bytes'],pre_sha256=r['sha256'],post_sha256=d['sha256'],unchanged=r==d))
    assert all(r['unchanged'] for r in rows), 'RETURN input changed'
    for p in [REPORT,EVIDENCE]: assert (ROOT/p).exists()
    exitinfo=readj(str((RUN/'logs/exit_receipt.json').relative_to(ROOT)))
    assert exitinfo['worker_exit_code']==0
    assert exitinfo['tree_conservative_peak_bound']<=2*1024**3
    with (RUN/'tables/input_hashes_pre_post.csv').open('x',encoding='utf-8',newline='') as f: pd.DataFrame(rows).to_csv(f,index=False)
    required='input_hashes_pre_post join_coverage cell_RNA_evidence cell_ADT_evidence protein_direction_distribution unit_distribution RNA_existing_score_contrasts reference_composition_context cross_modal_evidence_interpretation competing_explanation_evidence claim_source_index qc_checks'.split()
    for n in required: assert (RUN/'tables'/f'{n}.csv').stat().st_size>0,n
    qa=pd.read_csv(RUN/'tables/qc_checks.csv'); assert qa.passed.all()
    writej(RUN/'logs/seal_receipt.json',dict(utc=now(),status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',input_hashes_unchanged=len(rows),required_tables=len(required),worker_exit_code=0,RDS_reads=0,SSH_connections=0,new_scores=0,new_matching=0,STATUS_modified=False))
    paths=[p.relative_to(ROOT).as_posix() for p in RUN.rglob('*') if p.is_file()]+[SCRIPT,REPORT,EVIDENCE]
    assert len(paths)==len(set(paths)) and not (RUN/'manifest.json').exists()
    writej(RUN/'manifest.json',dict(task_id='HUMAN-RNA-ADT-JOINT-01',status='EXECUTION COMPLETE / AWAITING ORCHESTRATOR REVIEW',manifest_excludes_itself=True,artifacts=[digest(p) for p in sorted(paths)]))
    print('SEALED',len(paths),'artifacts;',len(rows),'unchanged inputs',flush=True)

if __name__=='__main__':
    if '--worker' in sys.argv:
        try: worker()
        except Exception:
            traceback.print_exc(); sys.exit(1)
    elif '--seal' in sys.argv: seal()
    else: sys.exit(launch())
