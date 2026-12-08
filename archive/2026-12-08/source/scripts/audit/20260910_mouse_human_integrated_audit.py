"""Independent, read-only reconciliation of existing Mouse/Human exports.

No RDS/matrix reads, scoring, threshold search, process launch or scientific writes.
Stdout is the audit receipt; optional --output exclusively creates a NEW audit JSON.
The one imported project module is probed only for its pure delivery predicate.
"""
import argparse
import csv
import functools
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
G = ROOT / 'results/MA_GDT_ALIAS_TR1_v1/run02/tables'
A = ROOT / 'results/MA_ID_ADT_EXPLORATORY_01_v1/run01/tables'
C = ROOT / 'results/MA_ID_TPEX_COMPETE_01_v1/run02/tables'
H = ROOT / 'results/HUMAN_CD8_BIOLOGY_01_v1'
T = ROOT / 'results/tables'
checks = []
out = {'scope': 'EXISTING_EXPORT_RECONCILIATION_AND_SYNTHETIC_DELIVERY_COUNTEREXAMPLE',
       'RDS_reads': 0, 'new_scientific_analysis': False}

def rows(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)

def table(path): return list(rows(path))
def truth(x):
    return True if str(x).lower() in ('true', '1') else False if str(x).lower() in ('false', '0') else None
def num(x):
    return None if str(x).lower() in ('', 'na', 'nan', 'none') else float(x)
def eq(a, b):
    a, b = num(a), num(b)
    return a is b if a is None or b is None else math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-10)
def test(name, condition, detail=None):
    checks.append({'check': name, 'passed': bool(condition), 'detail': detail})
def idx(rs, key='cell_key'):
    d = {r[key]: r for r in rs}
    assert len(d) == len(rs), 'Duplicate source keys'
    return d
def logical_and(*v): return False if False in v else None if None in v else True
def logical_or(*v): return True if True in v else None if None in v else False
def inv(v): return None if v is None else not v
def views(r):
    b = lambda x: truth(r[x])
    return {'N': logical_and(b('naive_Tcm_high'), inv(b('checkpoint_context_high'))),
            'M': logical_and(logical_or(b('memory_support_high'), b('GZMK_associated_high')),
                             inv(b('checkpoint_context_high')), inv(b('activation_context_high')), inv(b('IEG_stress_high'))),
            'A': logical_and(b('activation_context_high'), logical_or(b('memory_preservation_high'), b('memory_support_high'), b('GZMK_associated_high')))}
def med(v):
    v = [x for x in v if x is not None]
    return statistics.median(v) if v else None
def quant(v, p):
    v = sorted(x for x in v if x is not None)
    if not v: return None
    k = (len(v)-1)*p
    lo, hi = math.floor(k), math.ceil(k)
    return v[lo]+(v[hi]-v[lo])*(k-lo)

# Mouse alias repair: independently replay the frozen IR2 decisions from exported counts.
old = idx(table(ROOT/'results/A1_TR1_IR2_v2_run03/tables/all_cell_membership.csv'))
raw = idx(table(G/'gamma_counts_15593.csv'))
shadow = idx(table(G/'upstream_membership_shadow.csv'))
flags = idx(table(ROOT/'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv'))
layer = idx(table(G/'layer_membership_v1.csv'))
gs = idx(table(G/'gdT_single_program_scores.csv'))
test('mouse_15593_keys', set(old) == set(raw) == set(shadow) and len(old) == 15593)
test('mouse_1757_keys', set(flags) == set(layer) == set(gs) and len(flags) == 1757)

def replay(r, gdt):
    b = lambda x: truth(r[x]) is True
    nt = b('b_strong_ir1') or b('myeloid_coherent_cell_ir1') or b('stromal_strong_ir1')
    t = 'DROP'
    if (b('strong_t_evidence_ir1') or b('borderline_t_evidence_ir1')) and (nt or not b('reliable_T_context_ir2')): t = 'HOLD'
    if b('strong_t_evidence_ir1') and b('reliable_T_context_ir2') and not nt: t = 'KEEP'
    competing = b('cd4_flag_ir1') or b('treg_strong_ir1') or gdt or b('nk_coherent_cell_ir1') or nt
    cd = 'HOLD' if t == 'HOLD' else 'DROP'
    if t == 'KEEP' and (competing or not b('reliable_CD8_context_ir2')): cd = 'HOLD'
    if t == 'KEEP' and not competing and b('reliable_CD8_context_ir2'):
        if num(r['cd8_detect_n']) >= 1: cd = 'KEEP'
        elif num(r['t_lineage_detect_n']) >= 3: cd = 'HOLD'
    return t, cd

errors = []
for k, r in raw.items():
    vals = [num(r[g]) for g in ('Trdc', 'Trgc1', 'Trgc2')]
    available = sum(v is not None for v in vals)
    detected = sum(v is not None and v > 0 for v in vals) if available else None
    new_flag = bool(available and detected >= 1)
    if not (eq(available, r['corrected_available']) and eq(detected, r['corrected_detect'])
            and new_flag == truth(shadow[k]['new_gdt_flag'])
            and replay(old[k], truth(old[k]['gdt_flag_ir1'])) == (old[k]['T_status'], old[k]['CD8_status'])
            and replay(old[k], new_flag) == (shadow[k]['shadow_T'], shadow[k]['shadow_CD8'])):
        errors.append(k)
test('mouse_count_detection_and_IR2_replay', not errors, errors[:5])
hold = {k for k in flags if shadow[k]['shadow_CD8'] == 'HOLD'}
L2 = {k for k,r in flags.items() if all(truth(r[x]) is True for x in ('memory_preservation_high','memory_anchor','memory_additional_anchor'))}
L3 = {k for k in L2 if truth(flags[k]['checkpoint_context_high']) is True and truth(flags[k]['context_anchor']) is True}
J = {k for k,r in flags.items() if truth(r['joint_flag']) is True}
test('mouse_L2_L3_derived_not_redefined', L2 == {k for k,r in layer.items() if truth(r['L2_memory_preserving_exploratory'])} and L3 == {k for k,r in layer.items() if truth(r['L3_memory_checkpoint_context'])} and J <= L3 <= L2)
test('mouse_entry_overlay_95', len(hold) == 95 and hold == {k for k,r in layer.items() if r['lineage_review']=='ENTRY_CONFLICT_REVIEW_HOLD'})
bad = []
for co in {r['cohort'] for r in gs.values()}:
    sub = [r for r in gs.values() if r['cohort']==co]
    q = quant([num(r['gdT_score_corrected']) for r in sub], .75)
    for r in sub:
        v = num(r['gdT_score_corrected'])
        expected = None if num(r['features_present']) != 3 else v > 0 and v >= q and num(r['gdT_detect_corrected']) >= 2
        if truth(r['gdT_high_corrected']) != expected or not eq(q,r['gdT_Q75_corrected']): bad.append(r['cell_key'])
test('mouse_saved_gdT_Q75_and_high', not bad, bad[:5])
out['mouse_alias'] = {'QC_cells':len(raw),'CD8':len(flags),'clusters':len({r['cluster'] for r in flags.values()}),
 'route_changes': dict(Counter(r['old_CD8']+'->'+r['shadow_CD8'] for r in shadow.values() if r['old_CD8']!=r['shadow_CD8'])),
 'T_route_changes':sum(r['old_T']!=r['shadow_T'] for r in shadow.values()),
 'CD8_review_hold_by_cohort':dict(Counter(flags[k]['cohort'] for k in hold)),
 'original_70_affected':sum(truth(flags[k]['Wang70']) is True for k in hold), 'joint_affected':sorted(J&hold),
 'L2':len(L2),'L3':len(L3),'joint':len(J),'L2_entry_clear':len(L2-hold),
 'joint_overlay':dict(Counter(layer[k]['joint_reviewed_overlay'] for k in J)),
 'gdT_panel_unavailable':sum(num(r['features_present'])!=3 for r in gs.values())}

# ADT: exact key/role closure; recompute previously executed medians only.
cw = [r for r in rows(ROOT/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv') if r['cell_key'] in flags]
am = idx(table(A/'cell_role_prelock.csv'))
test('ADT_exact_607_keys_namespaces', len(cw)==607 and set(am)=={r['cell_key'] for r in cw} and len({(r['dataset'],r['library'],r['raw_barcode']) for r in cw})==607)
bad=[]
for r in cw:
    k=r['cell_key']; a=am[k]
    if not (r['dataset']==flags[k]['cohort']==a['cohort'] and r['biological_unit']==flags[k]['registered_unit']==a['registered_unit']
       and r['library']==a['library'] and r['raw_barcode']==a['raw_barcode'] and r['raw_column_1based']==a['raw_column_1based']
       and truth(a['target'])==(k in L2-hold) and truth(a['entry_conflict'])==(k in hold)
       and all(truth(a['view_'+v])==vv for v,vv in views(flags[k]).items())): bad.append(k)
test('ADT_roles_from_original_RNA_and_corrected_entry', not bad, bad[:5])
pv={(r['cell_key'],r['marker']):r for r in rows(A/'cell_protein_values.csv')}
test('ADT_607_by_15_unique_values',len(pv)==607*15 and {k for k,m in pv}==set(am))
bad=[]
for (k,m),r in pv.items():
    n=num(r['count']);d=num(r['CLR_denominator_mean_log1p'])
    if r['measurement_status'].startswith('MEASURED') and not (eq(math.log1p(n),r['log1p']) and eq(math.log1p(n)-d,r['CLR'])):bad.append((k,m))
test('ADT_log1p_and_CLR_given_exported_denominator',not bad,bad[:5])
afields=('cohort','pool','tissue','library','mode','comparison')
actual=defaultdict(set)
for r in rows(A/'comparison_membership.csv'):actual[tuple(r[x] for x in afields)+(r['role'],)].add(r['cell_key'])
bad=[];nrows=0
for r in rows(A/'same_pool_comparisons.csv'):
    base=tuple(r[x] for x in afields);v=r['comparison'][-1]
    group={k for k,a in am.items() if a['cohort']==r['cohort'] and a['registered_unit']==r['pool'] and a['tissue']==r['tissue'] and (r['mode']=='SAME_POOL_LANE_MERGED_DESCRIPTIVE' or a['library']==r['library'])}
    target=group & (L2-hold)
    reference={k for k in group-L2-hold if views(flags[k])[v] is True}
    sets={'target':target,'reference':reference}
    if any(sets[role]!=actual[base+(role,)] for role in sets):bad.append(('membership',base));continue
    mm={}
    for role,kk in sets.items():
        values=[num(pv[(k,r['marker'])][r['scale']]) for k in kk if pv[(k,r['marker'])]['measurement_status'].startswith('MEASURED')]
        mm[role]=med(values)
        if not (eq(len(kk),r['n_'+role]) and eq(len(values),r['n_'+role+'_measured']) and eq(mm[role],r[role+'_median'])):bad.append((role,base,r['marker'],r['scale']))
    delta=None if None in mm.values() else mm['target']-mm['reference']
    if not eq(delta,r['median_difference']):bad.append(('delta',base))
    nrows+=1
test('ADT_all_saved_primary_comparison_memberships_and_medians',not bad,{'rows':nrows,'examples':bad[:5]})
norm=table(A/'normalization_sensitivity.csv');lane=table(A/'lane_sensitivity.csv');av=table(A/'target_reference_availability.csv')
out['mouse_ADT']={'mapped':len(am),'by_cohort':dict(Counter(r['cohort'] for r in am.values())),
 'L2_mapped':len(set(am)&L2),'entry_clear_target':len(set(am)&(L2-hold)),'joint_mapped':len(set(am)&J),
 'availability':dict(Counter(r['mode']+'|'+r['evaluable'] for r in av)),
 'normalization_agreement':dict(Counter(r['direction_agreement'] for r in norm)),
 'lane_status':dict(Counter(r['status'] for r in lane)),
 'joint_cases':{k:{'pool':am[k]['registered_unit'],'CD279_count':pv[k,'CD279']['count'],
    'reference_N_M_A':{v:sum(a['registered_unit']==am[k]['registered_unit'] and a['cohort']==am[k]['cohort'] and a['library']==am[k]['library'] and kk!=k and kk not in hold and views(flags[kk])[v] is True for kk,a in am.items()) for v in ('N','M','A')},
    'new_HOLD_removed_from_M':[kk for kk,a in am.items() if a['registered_unit']==am[k]['registered_unit'] and a['cohort']==am[k]['cohort'] and a['library']==am[k]['library'] and kk in hold and views(flags[kk])['M'] is True]} for k in set(am)&J},
 'posthoc_Hashtag3_cases':{k:{m:pv[k,m]['count'] for m in ('CD279','CD62L','CD127')} for k in ('Slenders2022::AATGCCATCGCTAAAC-1','Slenders2022::AGTGCCGCAAGAGAGA-1')}}

# Competing explanations: independently reconstruct partitions, unit/cluster groups and saved statistics.
cm=idx(table(C/'cell_role_partition_prelock.csv'))
parts={k:('JOINT_WORKING' if k in J else 'CONTEXT_NOT_JOINT' if k in L3 else 'BROAD_NOT_CONTEXT_SELECTED' if k in L2 else 'OUTSIDE_L2') for k in flags}
test('COMPETE_partition_and_role_closure',set(cm)==set(flags) and all(r['partition']==parts[k] and truth(r['entry_review_hold'])==(k in hold) and all(truth(r['view_'+v])==vv for v,vv in views(flags[k]).items()) for k,r in cm.items()))
sc=idx(table(ROOT/'results/MA_S1_v1/run01/tables/cell_program_scores.csv'))
pan={(r['cohort'],r['program']):truth(r['interpretable']) for r in rows(ROOT/'results/MA_S1_v1/run01/tables/panel_interpretability.csv')}
eight={'Cd44','Cd69','Nr4a1','Ifng','Bcl2','Il7r','Id2','Eomes'}
genes={(r['cell_key'],r['gene']):r for r in rows(ROOT/'results/MA_S1_v1/run01/tables/cell_marker_evidence.csv') if r['gene'] in eight}
groups=defaultdict(set)
for k,f in flags.items():
    for lib,mode in [('ALL','UNIT')]+([(am[k]['library'],'LIBRARY')] if f['cohort']=='Lavillegrand2024' else []):
        groups[(f['cohort'],f['registered_unit'],f['tissue'],lib,mode)].add(k)
@functools.lru_cache(None)
def members(co,unit,tissue,lib,mode,cl,part,v):
    pool={k for k in groups[(co,unit,tissue,lib,mode)]-hold if cl=='ALL' or flags[k]['cluster']==cl}
    return ({k for k in pool if parts[k]==part}, {k for k in pool-L2 if views(flags[k])[v] is True})
@functools.lru_cache(None)
def val(k,f,kind,metric):
    if kind=='depth':return num(sc[k][f]),None
    if kind=='gene':
        r=genes[k,f]
        return (num(r[metric]),num(r['raw_count'])>0) if truth(r['measured']) is True else (None,None)
    if f=='gdT_boundary':
        r=gs[k]
        return (num(r['gdT_score_corrected']),num(r['gdT_detect_corrected'])>=2) if num(r['features_present'])==3 else (None,None)
    return (num(sc[k][f+'_score']),num(sc[k][f+'_detect_n'])>=2) if pan[flags[k]['cohort'],f] is True else (None,None)
bad=[];nrows=0;evaluable=0;contexts={}
for r in rows(C/'unit_competing_state_contrasts.csv'):
    key=tuple(r[x] for x in ('cohort','unit','tissue','library','mode','cluster','target_partition','reference'))
    sets=dict(zip(('target','reference'),members(*key))); mm={}
    for role,kk in sets.items():
        values,dets=zip(*(val(k,r['feature'],r['kind'],r['metric']) for k in kk)) if kk else ([],[])
        vv=[x for x in values if x is not None];dd=[x for x in dets if x is not None]
        mm[role]=med(vv)
        exp={'n_'+role:len(kk),role+'_n_measured':len(vv),role+'_median':mm[role],role+'_q25':quant(vv,.25),role+'_q75':quant(vv,.75),role+'_n_detection_measured':len(dd),role+'_detection_fraction':sum(dd)/len(dd) if dd else None}
        for field,x in exp.items():
            if not eq(x,r[field]):bad.append((key,r['feature'],field));break
    delta=None if None in mm.values() else mm['target']-mm['reference']
    if not eq(delta,r['median_difference']):bad.append((key,r['feature'],'median_difference'))
    if delta is not None:evaluable+=1
    if r['mode']=='UNIT' and r['cluster']=='ALL':contexts[key]=bool(sets['target'] and sets['reference'])
    nrows+=1
test('COMPETE_existing_160380_statistics_reconciled',not bad,{'rows':nrows,'examples':bad[:5]})
out['mouse_compete']={'partition_all':dict(Counter(parts.values())),
 'partition_main':dict(Counter(parts[k] for k in L2-hold)),'reference_query_universe':len(set(flags)-L2-hold),
 'comparison_feature_rows':nrows,'nonmissing_difference_rows':evaluable,'UNIT_contexts':len(contexts),'UNIT_evaluable':sum(contexts.values())}

# Human fixed population/sample semantics: no new feature effects are computed.
hm=idx(table(T/'atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv'),'barcode')
samples=table(T/'atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv')
b1=table(T/'atlas_CD8_B1_function01_candidate_reference_membership.csv')
hc={k for k,r in hm.items() if truth(r['in_candidate127'])};hs={k for k,r in hm.items() if truth(r['in_supporting473'])}
primary=[r for r in b1 if r['population_role']=='primary_reference' and r['reference_ratio']=='primary_1to5']
cp=[r for r in b1 if r['population_role']=='candidate_primary_126']
pc=idx(cp,'barcode');per=defaultdict(list)
for r in primary:per[r['pairing_candidate_barcode']].append(r)
test('human_16323_127_473_and_matching',len(hm)==16323 and len(hc)==127 and len(hs)==473 and not hc&hs and len(pc)==126 and len(primary)==630 and len({r['barcode'] for r in primary})==630 and set(per)==set(pc) and all(len(rr)==5 for rr in per.values()))
test('human_primary_references_eligible_same_stratum',all(r['barcode'] in hm and r['barcode'] not in hc|hs and all(r[f]==pc[r['pairing_candidate_barcode']][f] for f in ('dataset','unit_id','cluster')) for r in primary))
keyed=defaultdict(list)
for r in hm.values():keyed[r['dataset'],r['sample_id']].append(r)
samplekeys={(r['dataset'],r['sample_id']) for r in samples};bad=[]
for r in samples:
    rr=keyed[r['dataset'],r['sample_id']]
    if not (eq(len(rr),r['n_cd8']) and eq(sum(truth(x['in_candidate127']) is True for x in rr),r['n_candidate127'])):bad.append((r['dataset'],r['sample_id']))
test('human_P54_sampleID_closure_no_loss',len(samplekeys)==len(samples)==54 and set(keyed)<=samplekeys and not bad,bad)
oldkeys={(r['dataset'],r['sample_batch']) for r in samples}
unmapped=[r for r in hm.values() if (r['dataset'],r['sample_batch']) not in oldkeys]
don=Counter((r['dataset'],r['donor_id'] or 'UNRESOLVED') for k,r in hm.items() if k in hc)
cov=table(H/'run02/tables/axis_coverage_prelock.csv')
test('human_prelock_all_axis_coverage_pass',len(cov)==20 and all(truth(r['coverage_pass']) and eq(num(r['measured'])/num(r['requested']),r['fraction']) for r in cov))
out['human_baseline']={'CD8':len(hm),'candidate':len(hc),'supporting':len(hs),'eligible_reference':len(hm)-len(hc|hs),
 'candidate_by_dataset':dict(Counter(hm[k]['dataset'] for k in hc)),'matched_candidate':len(pc),'primary_reference':len(primary),
 'matched_strata':len({(r['dataset'],r['unit_id'],r['cluster']) for r in cp}), 'unmatched_candidate':sorted(hc-set(pc)),
 'sample_register':len(samples),'zero_CD8_samples':sum(num(r['n_cd8'])==0 for r in samples),
 'old_sample_batch_bad_join_cells':len(unmapped),'old_bad_join_keys':len({(r['dataset'],r['sample_batch']) for r in unmapped}),
 'candidate_donor_groups':{'|'.join(k):v for k,v in don.items()},'actual_new_axis_effects':'NOT_EXECUTED; coverage prelock only'}

# Pure synthetic delivery counterexamples. Do not call any launcher or source R.
sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT/'scripts/atlas'))
import HUMAN_CD8_BIOLOGY_01_e2e_runtime_v1 as runtime
import HUMAN_CD8_BIOLOGY_01_e2e_delivery_v1 as delivery
run=H/'e2e_ir1_preflight01'
readj=lambda p:json.loads(p.read_text(encoding='utf-8-sig'))
qa=readj(run/'logs/figure_QA_bound.json');ir=readj(run/'logs/interpretation_review_bound.json')
proc={'status':'EXIT_CONFIRMED','exit_code':0}
empty,_=delivery.evaluate(run,'synthetic',proc,qa,ir,[])
man=runtime.manifest_for(run,[p for p in run.rglob('*') if p.is_file()])
removed=[r for r in man if r['path']!='tables/new_axis_cell_scores.csv']
missing,_=delivery.evaluate(run,'synthetic',proc,qa,ir,removed)
canonical=readj(run/'logs/output_manifest.json')
test('human_existing_74_manifest_valid_not_a_real_analysis_result',len(canonical)==74 and runtime.verify_manifest(ROOT,canonical))
counts=['nominal_candidates','nominal_references','measured_candidates','measured_references','contributing_candidates','contributing_references']
directions=table(run/'tables/cohort_direction_summary.csv')
ug=defaultdict(list)
for r in rows(run/'tables/all_unit_effects.csv'):ug[tuple(r[f] for f in ('view','contrast','dataset','feature'))].append(r)
bad=[]
for r in directions:
    key=tuple(r[f] for f in ('view','contrast','dataset','feature'));rr=ug[key]
    vv=[x for x in rr if truth(x['applicable']) is True and num(x['effect']) is not None]
    qq=[x for x in vv if num(x['n_candidate_qualifying'])>=3 and num(x['n_reference_qualifying'])>=5]
    mm=med([num(x['effect']) for x in vv]);sgn=lambda x:(x>0)-(x<0)
    agree=sum(sgn(num(x['effect']))==sgn(mm) for x in qq)/len(qq) if qq and mm is not None and mm!=0 else None
    expected={'n_units':len(rr),'n_evaluable':len(vv),'n_qualified':len(qq),'median_effect':mm,
              'positive':sum(num(x['effect'])>0 for x in vv),'zero':sum(num(x['effect'])==0 for x in vv),
              'negative':sum(num(x['effect'])<0 for x in vv),'qualified_agreement':agree}
    label='CONSISTENT_WORKING_UNIT_DIRECTION' if len(qq)>=6 and agree is not None and agree>=.7 else 'COVERAGE_LIMITED_OR_HETEROGENEOUS'
    if any(not eq(x,r[f]) for f,x in expected.items()) or label!=r['descriptive_consistency']:bad.append(key)
test('human_798_synthetic_unit_direction_summaries_independent_recalculation',not bad,{'rows':len(directions),'examples':bad[:5]})
na=[r for r in directions if truth(r['applicable']) is False]
out['confirmed_Human_delivery_defects']={'empty_manifest_accepted':empty['evidence_package_complete'],
 'missing_required_score_manifest_record_accepted':missing['evidence_package_complete'],
 'existing_manifest_records':len(canonical),'synthetic_direction_rows':len(directions),
 'not_applicable_rows':len(na),'not_applicable_all_six_counts_zero_rows':sum(all(eq(r[f],0) for f in counts) for r in na),
 'scope_note':'Counterexamples leave all original files untouched. Valid current 74-record package is not alleged to be missing these files.'}
out['checks']=checks
out['reconciliation_failed_checks']=[r for r in checks if not r['passed']]
out['reconciliation_passed']=not out['reconciliation_failed_checks']
args=argparse.ArgumentParser();args.add_argument('--output');a=args.parse_args()
payload=json.dumps(out,ensure_ascii=False,indent=2)
if a.output:
    dest=Path(a.output).resolve()
    if not dest.is_relative_to(ROOT/'reports/reviews'):raise ValueError('AUDIT_OUTPUT_ONLY')
    with dest.open('x',encoding='utf-8') as f:f.write(payload+'\n')
print(payload)
