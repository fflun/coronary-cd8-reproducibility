"""Controller package/aggregation checks and bounded formula spot-checks; no main rerun."""
from pathlib import Path
import hashlib,json
import pandas as pd
import numpy as np
ROOT=Path(__file__).resolve().parents[2]; B=ROOT/'results/MA_R2_v1/run01'; S=ROOT/'results/MA_S1_v1/run01/tables'
checks={}
def ck(k,v): checks[k]=bool(v)
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for x in iter(lambda:f.read(1048576),b''):h.update(x)
    return h.hexdigest()
def rd(n):return pd.read_csv(B/'tables'/f'{n}.csv')
m=pd.read_csv(B/'output_manifest.csv')
ck('manifest_sha',sha(B/'output_manifest.csv')=='37c7c5aa27df5deb0507e5fd4dc983532aaac7612b6a02e79f1ee663a2b4f0cb')
ck('60_output_hash_bytes',len(m)==60 and all((B/r.relative_path).stat().st_size==r.bytes and sha(B/r.relative_path)==r.sha256 for r in m.itertuples()))
ck('taskbook_sha',sha(ROOT/'reports/tasks/MA-R2_executor_task_v1.md')=='5fef20490060ad7f328a434c88b9208c2f61d7019b7df792e141972a5461d4ac')
i=rd('input_pre_post');ck('37_input_snapshots',len(i)==37 and (i.pre_sha256==i.post_sha256).all() and (i.pre_sha256==i.expected_sha256).all() and (i.pre_bytes==i.post_bytes).all())
l=rd('local_source_post_hash');immutable=l[~l.relative_path.eq('STATUS.md')]
ck('live_local_inputs',all(sha(Path(r.path))==r.expected_sha256==r.post_sha256 for r in immutable.itertuples()))
ledger=l[l.relative_path.eq('STATUS.md')];ck('STATUS_execution_snapshot',(ledger.expected_sha256==ledger.post_sha256).all() and len(ledger)==1)
s=pd.read_csv(S/'cell_program_scores.csv').set_index('cell_key'); f=rd('S1_flags_readonly').set_index('cell_key')
original_f=pd.read_csv(S/'thresholds_and_working_flags.csv').set_index('cell_key')
ck('1757_flags_unchanged',len(f)==1757 and f.index.is_unique and f.equals(original_f))
keys=rd('key_closure').set_index('cell_key');ck('partition_units_unchanged',set(keys.index)==set(s.index) and keys.cluster.equals(s.cluster.reindex(keys.index)) and keys.registered_unit.equals(s.registered_unit.reindex(keys.index)))
ck('13_dispositions',f.joint_flag.sum()==13 and f[f.joint_flag].joint_class.value_counts().to_dict()=={'UNRESOLVED':10,'joint_evidence_with_boundary':3})
u=rd('unit_split_coherence'); primary=u[u.view=='PRIMARY1757'];ck('290_unit_tests_99_evaluable',len(primary)==290 and primary.rho_depth.notna().sum()==99 and primary.rho_raw.notna().sum()==99)
co=rd('cohort_split_summary'); classes=rd('program_consistency_class')
group_errors=[]
for r in co.itertuples():
    a=u[(u.view==r.view)&(u.cohort==r.cohort)&(u.test==r.test)][r.metric].dropna()
    if len(a)!=r.n_evaluable_units or not np.isclose(a.median(),r.median,equal_nan=True) or not np.isclose((a>0).mean(),r.positive_fraction,equal_nan=True):group_errors.append((r.view,r.cohort,r.test,r.metric))
ck('unit_to_cohort_aggregation',not group_errors)
class_errors=[]
for r in classes.itertuples():
    c=co[(co.view==r.view)&(co.test==r.program)]
    raw=c[c.metric=='rho_raw'].set_index('cohort');dep=c[c.metric=='rho_depth'].set_index('cohort')
    chosen=raw.index[(raw.n_evaluable_units>=2)&(dep.n_evaluable_units>=2)]
    a=raw.loc[chosen,'median'];d=dep.loc[chosen,'median'];fr=dep.loc[chosen,'positive_fraction']
    loo=[d.drop(x).median() for x in chosen] if len(chosen)>1 else []
    positive=len(chosen)>=3 and (a>0).all() and (d>0).all() and d.median()>=.2 and (fr>=2/3).all() and min(loo)>0
    expected='INSUFFICIENT_EVALUABLE_COVERAGE' if len(chosen)<3 else 'COHORT_CONSISTENT_PROGRAM_SUPPORT' if positive else 'MIXED_OR_COHORT_DEPENDENT'
    if expected!=r.status or len(chosen)!=r.n_evaluable_cohorts or not np.isclose(d.median(),r.median_cohort_rho_depth,equal_nan=True):class_errors.append(r.program)
ck('all20_classifications',not class_errors and len(classes)==20)
pc=classes[classes.view=='PRIMARY1757'];ck('four_supported_only',set(pc[pc.status=='COHORT_CONSISTENT_PROGRAM_SUPPORT'].program)=={'memory_preservation','naive_Tcm','cytotoxic','GZMK_associated'})
ck('checkpoint_only1cohort',pc.set_index('program').loc['checkpoint_context','n_evaluable_cohorts']==1)
ld=rd('LODO_source_consistency');ck('190_LODO_rows',len(ld)==190 and not ld.duplicated(['kind','test','metric','held_out_cohort']).any())
allco=pd.concat([co,rd('cohort_axis_summary')]); errors=[]
for r in ld.itertuples():
    c=allco[(allco.view=='PRIMARY1757')&(allco.kind==r.kind)&(allco.test==r.test)&(allco.metric==r.metric)]
    held=c[c.cohort==r.held_out_cohort].iloc[0];train=c[(c.cohort!=r.held_out_cohort)&(c.n_evaluable_units>=2)]
    valid=len(train)>=2 and held.n_evaluable_units>=2
    ref=train['median'].median() if len(train)>=2 else np.nan
    if valid!=(r.status=='RETROSPECTIVE_SOURCE_HELD_OUT') or len(train)!=r.n_reference_cohorts or not np.isclose(ref,r.reference_median,equal_nan=True):errors.append(r.test)
ck('LODO_denominators_reference',not errors)
ck('checkpoint_split_LODO_not_evaluable',(ld[(ld.kind=='split')&(ld.test=='checkpoint_context')].status=='NOT_EVALUABLE').all())
leave=rd('leave_largest_unit_definition');ck('leave_largest_count_not_target',all(r.removed_unit==s[s.cohort==r.cohort].registered_unit.value_counts().sort_index().idxmax() for r in leave.itertuples()))
sens=rd('prespecified_sensitivity');z=sens[(sens.view=='LEAVE_LARGEST_N_UNIT')&(sens.metric=='rho_depth')&(sens.kind=='split')].set_index('test')
ck('memory_largest_unit_coverage_loss',z.loc['memory_preservation','n_evaluable_cohorts']==1)
# Bounded independent formula checks: first eligible unit per cohort for each of three prespecified programs.
raw=pd.read_csv(S/'cell_marker_evidence.csv');expr=raw.pivot(index='cell_key',columns='gene',values='display_log1p')
splits=pd.read_csv(ROOT/'results/tables/MA-R2_split_design_v1.tsv',sep='\t').set_index('program')
spots=[]
for program in ['memory_preservation','checkpoint_context','naive_Tcm']:
    eligible=primary[(primary.test==program)&primary.rho_depth.notna()].sort_values('registered_unit').groupby('cohort',sort=True).head(1)
    for r in eligible.itertuples():
        cells=s[s.registered_unit==r.registered_unit];e=expr.loc[cells.index];n=len(cells)
        halves=[]
        for field in ['half_A','half_B']:
            genes=splits.loc[program,field].split(';')
            halves.append(((e[genes].rank(method='average')-.5)/n).mean(axis=1).rank(method='average').to_numpy())
        a,b=halves;X=np.column_stack([np.ones(n),np.log1p(cells.nCount_native).rank(method='average'),cells.nFeature_native.rank(method='average')])
        ab=np.column_stack([a,b]);res=ab-X@np.linalg.pinv(X)@ab
        rr=np.corrcoef(a,b)[0,1];dd=np.corrcoef(res.T)[0,1]
        spots.append(dict(cohort=r.cohort,unit=r.registered_unit,program=program,raw_abs_diff=abs(rr-r.rho_raw),depth_abs_diff=abs(dd-r.rho_depth)))
ck('bounded_formula_spotchecks',len(spots)>0 and max(max(x['raw_abs_diff'],x['depth_abs_diff']) for x in spots)<1e-10)
ck('target_not_ready_preserved',rd('target_readiness').status.eq('NOT_READY').all())
ck('executor_QC_no_failure',rd('qc_checks').passed.all() and rd('fixture_checks').passed.all())
result=dict(checks=checks,all_pass=all(checks.values()),n_checks=len(checks),formula_spotchecks=spots,
  authorization_verified='Executor user_message 2026-09-07T15:57:12.085Z: 正式执行 MA-R2',
  scope='local hashes and aggregation; bounded native-sidecar correlations only; no main rerun/RDS read',
  review_status='READY_FOR_CONTROLLER_LIMITED_ACCEPTANCE' if all(checks.values()) else 'REVIEW_DISCREPANCY')
dest=ROOT/'results/tables/MA-R2_controller_checks_v1.json'
with dest.open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps(result,ensure_ascii=False))
