"""M3 isolated deterministic legacy/shadow; synthetic tests before real cells."""
import os,json,copy,math,datetime
from pathlib import Path
os.environ['OMP_NUM_THREADS']=os.environ['OPENBLAS_NUM_THREADS']=os.environ['MKL_NUM_THREADS']='1'
import pandas as pd
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01';OUT=RUN/'tables/M3_revision01'
PROGRAMS=['T_CD8_identity','naive_Tcm','memory_preserving_candidate','activation_dysfunction_context','GZMK_transitional','cytotoxic_terminal','cycling','IFN_response','activation_HLAII','immediate_early_stress','NK_like_boundary','competing_lineage_contamination']
ALLOWED={'activated_CD8_overlap','memory_preserving_candidate_context_sparse'}
DYS='dysfunction_exhaustion_associated_context_only'
def emit(name,rows):
    with (OUT/(name+'.csv')).open('x',encoding='utf-8',newline='') as f:pd.DataFrame(rows).to_csv(f,index=False,na_rep='NA')
def tf(v):return None if pd.isna(v) else str(v).lower()=='true'
def finite(v):return v is not None and not pd.isna(v)
def flags(x):
    def flag(p,s,h):return x['score_'+p]>=s and x['hits_'+p]>=h
    return dict(gzmk=flag('GZMK_transitional',.60,3),activated=flag('activation_dysfunction_context',.55,3) or flag('activation_HLAII',.55,3),
      cyto=flag('cytotoxic_terminal',.70,3),nk=flag('NK_like_boundary',.70,2),dys=flag('activation_dysfunction_context',.70,3),
      cycling=flag('cycling',.70,2),ifn=flag('IFN_response',.70,2),stress=flag('immediate_early_stress',.70,2),
      competing=flag('competing_lineage_contamination',.70,2),naive=flag('naive_Tcm',.60,3))
def complete(x):return all(finite(x.get(k)) for k in ['cluster','main','strict','tier','reference_naive']+[t+p for p in PROGRAMS for t in ['score_','hits_']])
def route(x):
    if not complete(x):return None
    f=flags(x);cl=x['cluster'];m=x['main']
    ordered=[(cl=='6' and x['reference_naive'],'ordinary_naive_Tcm_compatible'),(cl=='6' and not m and not x['reference_naive'],'not_distinguishable_from_naive_Tcm'),
      (not m and cl=='1','GZMK_transitional_overlap'),(not m and cl=='7','cytotoxic_terminal_boundary'),(not m and cl=='8','cycling_confounded'),(not m and cl=='10','IFN_confounded'),(not m and cl in ['5','9'],'activation_stress_confounded'),
      (m and f['cycling'],'cycling_confounded'),(m and f['ifn'],'IFN_confounded'),(m and f['stress'],'activation_stress_confounded'),(m and f['nk'],'NK_like_boundary_unresolved'),(m and f['cyto'],'cytotoxic_terminal_boundary'),(m and f['gzmk'],'GZMK_transitional_overlap'),(m and cl=='6' and f['naive'],'not_distinguishable_from_naive_Tcm'),
      (m and f['dys'],DYS),(m and f['activated'],'activated_CD8_overlap'),(x['tier']=='candidate_context_supported','memory_preserving_candidate_context_supported'),(x['tier']=='candidate_memory_preserving_only','memory_preserving_candidate_context_sparse'),(x['tier']=='unresolved_confounded_candidate','dataset_specific_unresolved'),
      (not m and f['nk'],'NK_like_boundary_unresolved'),(not m and f['competing'],'dataset_specific_unresolved')]
    return next((name for ok,name in ordered if ok),None)
def gates(x,forced_class=None):
    if not complete(x):return dict(status='NOT_EVALUABLE',legacy=None,shadow=None,strict=None,working_class=None)
    wc=route(x)
    if forced_class is not None and forced_class!=wc:return dict(status='INPUT_CONFLICT',legacy=None,shadow=None,strict=None,working_class=wc)
    f=flags(x)
    common=(x['main'] and x['tier'] in ['candidate_context_supported','candidate_memory_preserving_only'] and
      x['score_T_CD8_identity']>=.40 and x['hits_T_CD8_identity']>=2 and
      x['score_memory_preserving_candidate']>=.60 and x['hits_memory_preserving_candidate']>=3 and
      x['score_activation_dysfunction_context']>=.55 and x['hits_activation_dysfunction_context']>=3 and
      not any(f[z] for z in ['cyto','nk','cycling','ifn','stress','competing','gzmk']) and not x['reference_naive'])
    legacy=common and wc in ALLOWED
    if wc is None:return dict(status='NOT_EVALUATED_IN_IDENTITY01',legacy=legacy,shadow=None,strict=None,working_class=None)
    shadow=common and wc in (ALLOWED|{DYS})
    strict=shadow and x['strict'] and x['score_activation_dysfunction_context']>=.70 and x['hits_activation_dysfunction_context']>=4
    return dict(status='EVALUABLE_RULE_ONLY',legacy=legacy,shadow=shadow,strict=strict,working_class=wc,common_without_class=common)
def fixture():
    x=dict(barcode='synthetic',cluster='0',main=True,strict=True,tier='candidate_context_supported',reference_naive=False)
    x.update({'score_'+p:.30 for p in PROGRAMS});x.update({'hits_'+p:0 for p in PROGRAMS})
    x.update(score_T_CD8_identity=.50,hits_T_CD8_identity=3,score_memory_preserving_candidate=.65,hits_memory_preserving_candidate=4,score_activation_dysfunction_context=.70,hits_activation_dysfunction_context=4)
    return x
def altered(**changes):x=fixture();x.update(changes);return x
def tests():
    rows=[]
    def test(n,ok,detail):rows.append(dict(test=n,passed=bool(ok),detail=detail,evidence='SYNTHETIC_ONLY_NOT_SCIENCE'))
    g=gates(fixture());test('T01',g['legacy'] is False and g['shadow'] is True and g['strict'] is True,'dysfunction-only structural reachability')
    g=gates(altered(score_activation_dysfunction_context=.699999));test('T02',g['working_class']=='activated_CD8_overlap' and g['strict'] is False,'09 route recomputed at boundary')
    g=gates(altered(hits_activation_dysfunction_context=3));test('T03',g['shadow'] is True and g['strict'] is False,'hits3 multi but not strict')
    test('T04',gates(altered(strict=False))['strict'] is False,'strict prerequisite')
    test('T05',all(gates(x)['shadow'] is False for x in [altered(score_T_CD8_identity=.399999),altered(hits_T_CD8_identity=1),altered(score_competing_lineage_contamination=.7,hits_competing_lineage_contamination=2)]),'T score/hits and competing veto')
    test('T06',gates(altered(score_memory_preserving_candidate=.599999))['shadow'] is False,'memory threshold unchanged')
    test('T07',all(gates(altered(**{'score_'+p:.7,'hits_'+p:2}))['shadow'] is False for p in ['cycling','IFN_response','immediate_early_stress']),'three existing state vetoes; not biological exclusion')
    test('T08',gates(altered(score_GZMK_transitional=.6,hits_GZMK_transitional=3))['shadow'] is False and gates(altered(cluster='6',reference_naive=True,score_naive_Tcm=.7,hits_naive_Tcm=3))['shadow'] is False,'GZMK and naive routes unchanged')
    test('T09',all(gates(altered(**{k:None}))['status']=='NOT_EVALUABLE' for k in ['tier']+[t+p for p in PROGRAMS for t in ['score_','hits_']]),'each required score/hit and label NA')
    test('T10',gates(fixture(),forced_class='activated_CD8_overlap')['status']=='INPUT_CONFLICT','inconsistent manual label rejected')
    a=altered(barcode='a');b=altered(barcode='b',strict=False)
    def batch(xs):
        if len({x['barcode'] for x in xs})!=len(xs):raise ValueError('duplicate barcode')
        return {x['barcode']:gates(x) for x in xs}
    duplicate=False
    try:batch([a,a])
    except ValueError:duplicate=True
    test('T11',batch([a,b])==batch([b,a]) and duplicate,'row order invariant; duplicate fails')
    test('T12',gates(altered(legacy_membership='candidate127'))==gates(altered(legacy_membership='supporting473')),'blind membership sidecar not an input')
    emit('synthetic_rule_tests',rows);assert all(r['passed'] for r in rows)
def main():
    OUT.mkdir(exist_ok=False)
    tests()
    probes=[]
    for axis in ['activation_dysfunction_context','activation_HLAII']:
        for hits in [2,3]:
            x=altered(score_activation_dysfunction_context=.30,hits_activation_dysfunction_context=0,score_activation_HLAII=.30,hits_activation_HLAII=0)
            x['score_'+axis]=.60;x['hits_'+axis]=hits
            actual=route(x)=='activated_CD8_overlap'
            probes.append(dict(axis=axis,hits=hits,expected_activated=hits>=3,actual_activated=actual,passed=actual==(hits>=3)))
    emit('activation_hits_boundary_tests',probes)
    assert all(p['passed'] for p in probes)
    state=pd.read_csv(ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv',float_precision='round_trip')
    identity=pd.read_csv(ROOT/'results/tables/atlas_CD8_identity01_candidate_cell_working_classes.csv',float_precision='round_trip').set_index('barcode')
    target=pd.read_csv(ROOT/'results/tables/atlas_CD8_target01_cell_proposed_status.csv',float_precision='round_trip').set_index('barcode')
    out=[];qc=[]
    for r in state.to_dict('records'):
        x={t+p:r[t+p] for p in PROGRAMS for t in ['score_','hits_']}
        x.update(barcode=r['barcode'],cluster=str(r['cluster']),main=tf(r['candidate_flag_main']),strict=tf(r['candidate_flag_strict']),tier=r['main_rule_candidate_tier'],reference_naive=str(r['cluster'])=='6' and tf(r['main_rule_naive_reference']))
        g=gates(x);b=x['barcode'];oldclass=identity.at[b,'working_class'] if b in identity.index else None
        qc.append(dict(barcode=b,identity_evaluated=b in identity.index,legacy_class_equal=g['working_class']==oldclass,
          legacy_multi_equal=g['legacy']==tf(target.at[b,'target_multi_axis_gate']),legacy_high_equal=(bool(g['legacy']) and x['strict'] and x['score_activation_dysfunction_context']>=.7 and x['hits_activation_dysfunction_context']>=4)==tf(target.at[b,'target_high_confidence_gate'])))
        out.append(dict(barcode=b,cluster=x['cluster'],legacy1227_main=x['main'],legacy188_strict=x['strict'],old_working_class=oldclass,
          reproduced_working_class=g['working_class'],status=g['status'],legacy_multi_axis=g['legacy'],rule_reachability_shadow=g['shadow'],strict_context_shadow=g['strict'],
          changed=g['shadow']!=g['legacy'] if g['shadow'] is not None else None,scope='RULE_DIAGNOSTIC_ONLY_NOT_MEMBERSHIP_OR_IDENTITY'))
    emit('legacy_reproduction_QC',qc)
    assert all(q['legacy_class_equal'] and q['legacy_multi_equal'] and q['legacy_high_equal'] for q in qc),'Legacy reproduction conflict; M3 STOP'
    old=pd.read_csv(RUN/'tables/rule_reachability_shadow.csv').set_index('barcode')
    revised=pd.DataFrame(out).set_index('barcode')
    compare_columns=['reproduced_working_class','status','legacy_multi_axis','rule_reachability_shadow','strict_context_shadow','changed']
    a=old[compare_columns].fillna('__NA__').astype(str);b=revised.reindex(old.index)[compare_columns].fillna('__NA__').astype(str)
    delta=a.ne(b).any(axis=1)
    emit('actual_impact_comparison',pd.DataFrame({'barcode':old.index,'any_result_changed':delta.values}))
    emit('rule_reachability_shadow',out)
    assert not delta.any(),'M3 actual result changed; stop and submit to Controller'
    changed=[r for r in out if r['changed'] is True]
    reasons=[dict(barcode=r['barcode'],cluster=r['cluster'],reason='Only addition of dysfunction-only allowed class; all numeric gates unchanged',strict_context_shadow=r['strict_context_shadow'],membership_change_authorized=False) for r in changed]
    if not reasons:reasons=[dict(barcode='NOT_APPLICABLE_ZERO_CHANGE',cluster='NA',reason='No real row changed; no threshold rescue',strict_context_shadow=False,membership_change_authorized=False)]
    emit('shadow_change_reasons',reasons)
    with (RUN/'logs/M3_revision01_receipt.json').open('x') as f:json.dump(dict(pid=os.getpid(),end=datetime.datetime.now(datetime.timezone.utc).isoformat(),synthetic_tests=12,legacy_rows=len(qc),changed=len(changed),shadow_multi=sum(r['rule_reachability_shadow'] is True for r in out),shadow_strict=sum(r['strict_context_shadow'] is True for r in out),scope='NOT_SCIENTIFIC_IDENTITY'),f,indent=2)
    print('M3 COMPLETE',len(changed),'rule changes; strict',sum(r['strict_context_shadow'] is True for r in out))
if __name__=='__main__':main()
