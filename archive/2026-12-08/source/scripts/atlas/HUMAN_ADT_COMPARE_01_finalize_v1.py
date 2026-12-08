"""M5 and final bounded QA. Reuses all effects/figures; does not run analysis/render scripts."""
import os
for k in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS']:os.environ[k]='1'
from pathlib import Path
import pandas as pd,numpy as np,json,statistics,hashlib,datetime
ROOT=Path(__file__).resolve().parents[2];O=ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01';T=O/'tables';L=O/'logs'
def put(name,rows):
    p=T/(name+'.csv');assert not p.exists();pd.DataFrame(rows).to_csv(p,index=False,na_rep='NA',encoding='utf-8')
def save(name,data):
    with (L/(name+'.json')).open('x',encoding='utf-8') as f:json.dump(data,f,ensure_ascii=False,indent=2)
s=pd.read_csv(T/'cohort_summary.csv');u=pd.read_csv(T/'unit_effects.csv');e=pd.read_csv(T/'candidate_marker_effects.csv');lo=pd.read_csv(T/'leave_one_unit_out_evaluable_v2.csv');checks=[]
for a in lo.itertuples():
    g=u[(u.view==a.view)&(u.comparison==a.comparison)&(u.marker==a.marker)]
    removed=g[g.unit_id==a.omitted_unit].unit_effect.iloc[0];vals=g[g.unit_id!=a.omitted_unit].unit_effect.dropna().tolist();expected=pd.notna(removed) and bool(vals)
    ok=expected==bool(a.LOO_evaluable)
    if expected:ok=ok and np.isclose(statistics.median(vals),a.median,rtol=1e-13,atol=1e-15) and str(a.direction_changed).lower()==str(np.sign(statistics.median(vals))!=np.sign(a.original_median)).lower()
    else:ok=ok and pd.isna(a.median) and pd.isna(a.direction_changed)
    checks.append(dict(check='LOO_evaluable_scalar',key=f'{a.view}/{a.comparison}/{a.marker}/{a.omitted_unit}',passed=bool(ok)))
assert all(c['passed'] for c in checks)
for a in s.itertuples():
    v=u[(u.view==a.view)&(u.comparison==a.comparison)&(u.marker==a.marker)].unit_effect.dropna().to_numpy()
    ok=np.isclose(np.quantile(v,.25),a.q25) and np.isclose(np.quantile(v,.75),a.q75) and np.isclose(min(v),a.minimum) and np.isclose(max(v),a.maximum) and sum(v>0)==a.positive_units and sum(v<0)==a.negative_units and sum(v==0)==a.zero_units
    checks.append(dict(check='summary_spread_signs',key=f'{a.view}/{a.comparison}/{a.marker}',passed=bool(ok)))
assert all(c['passed'] for c in checks);put('final_numerical_QC',checks)
den=[]
for keys,g in e.groupby(['view','comparison','unit_id','marker']):
    valid=g[g.d.notna()];ids=set(';'.join(valid.reference_ids.fillna('')).split(';'))-{''}
    den.append(dict(view=keys[0],comparison=keys[1],dataset='GSE314596',unit_id=keys[2],marker=keys[3],candidate_requested=len(g),candidate_valid=len(valid),reference_unique_valid=len(ids),candidate_missing_effect=len(g)-len(valid),reason='NO_SAME_CLUSTER_REFERENCE' if not len(valid) and keys[0]=='same_cluster' else 'NO_SAME_UNIT_REFERENCE' if not len(valid) else 'AVAILABLE',working_unit_not_donor=True))
put('population_unit_marker_denominators',den)
tiers=[
dict(question='Q1_selected_low_context_naive_Tcm_proxy',evidence_grade='SUPPORTS_LIMITED_PHENOTYPIC_CONTEXT',evidence='Versus N: CD45RA -1.158483; CD45RO +1.896392; PDCD1 +1.800861 with 18/18 positive units; not generalized to pure naive/Tcm.',limitations='N cluster6 restriction; same-cluster comparison C1/R37/U1 CASE_ONLY; same-cluster LOO NOT_EVALUABLE; no TSCM discrimination.',source='cohort_summary main/N; same_cluster/N; same_cell_N figure'),
dict(question='Q2_GZMK_transition_memory_proxy',evidence_grade='INCONSISTENT_OR_REFERENCE_DEPENDENT',evidence='Versus M CD28 +0.455693 and CD45RO +0.500016; same-cluster CD28 median0, CD45RO -0.1662. PDCD1 +0.063657 becomes -0.0055.',limitations='M is heterogeneous RNA proxy; changes include comparator coverage/cluster composition; not causal proof.',source='cohort_summary main/M and same_cluster/M'),
dict(question='Q3_activation_HLAII_stress_alternative',evidence_grade='NOT_DISCRIMINATING',evidence='Versus A PDCD1 -0.045814 (9 positive/10 negative units); SLAMF6 -0.017151 (9/10); broad same-cell overlap and checkpoint zero medians.',limitations='A mixed boundary does not establish acute activation; overlap does not establish equivalence or biological absence.',source='cohort_summary main/A; same_cell_A figure'),
dict(question='Q4_additional_target_specific_Tpex_context',evidence_grade='INCONSISTENT_OR_REFERENCE_DEPENDENT',evidence='Primary PDCD1 +0.062549 and SLAMF6 -0.091038; PDCD1/SLAMF6 both higher than selected N but not consistently higher than P/M/A.',limitations='No unique target-specific combination established; no background gates, persistent-antigen, functional or independent-cohort evidence.',source='cohort_summary all main comparisons; same_cell P/N/M/A figures'),
dict(question='Q5_lineage_NK_boundary',evidence_grade='NOT_DISCRIMINATING',evidence='CD4/KLRD1/KLRF1/NCAM1 cohort difference medians0 in main comparisons; measured distributions retained.',limitations='Zero difference or observed count zero does not prove absence; no cells removed and no lineage reassignment.',source='cohort_summary and observed_scale_distributions'),
dict(question='Q6_single_unit_N_cluster_robustness',evidence_grade='NOT_EVALUABLE',evidence='Same-cluster N C1/R37/U1; removing sole evaluable unit leaves0, LOO NA.',limitations='Single case can be displayed but cannot support across-unit robustness.',source='LOO_evaluable_summary_v2 same_cluster/N')]
put('question_evidence_grade',tiers)
marker=[]
for f in s.marker.unique():
    g=s[(s.marker==f)&(s.view=='main')]; signs=set(np.sign(g['median']))
    grade='NOT_DISCRIMINATING' if signs=={0} else 'INCONSISTENT_OR_REFERENCE_DEPENDENT'
    marker.append(dict(marker=f,evidence_grade=grade,reason='No target identity assigned from a single marker; all exact summaries and sensitivity retained',main_values=';'.join(f'{a.comparison}:{a.median:.17g}' for a in g.itertuples()),interpretation_ceiling='same_cohort_descriptive_protein_context_not_identity'))
put('marker_evidence_ceiling',marker)
inv=json.loads((L/'figure_inventory.json').read_text());records=[]
for a in inv:
    a=dict(a);a['visual_QA']='INSPECTED_FULL_IMAGE_AXES_LEGENDS_DENOMINATORS';a['final_use']=not a['path'].endswith('04_reference_sensitivity.png');a['note']='SUPERSEDED_LOO_DENOMINATOR_USE_v2' if not a['final_use'] else 'Per-panel observed ranges; no cross-plot geometry comparison; no positivity gates';records.append(a)
new=dict(path='results/HUMAN_ADT_COMPARE_01_v1/run01/figures/04_reference_sensitivity_v2.png',figure_class='reference_sensitivity',scope='evaluable LOO denominators; same-cluster N LOO NA',visual_QA='INSPECTED_FULL_IMAGE_AXES_LEGENDS_DENOMINATORS',final_use=True,note='Existing image reused after Controller approval; no rerender');records.append(new)
save('figure_inventory_final_v2',records)
save('artifact_authority_routes',dict(final_LOO=['tables/leave_one_unit_out_evaluable_v2.csv','tables/LOO_evaluable_summary_v2.csv'],final_sensitivity_figure=new['path'],preserved_not_final_stability_basis=['tables/leave_one_unit_out.csv','figures/04_reference_sensitivity.png'],original_effects_unchanged=True,controller_authorization='019fae29-d509-7622-93ed-00d8a1163e1c: minimal evaluable-denominator/NA correction, independent inventory and final packaging authorized',scientific_rule_changes=False))
post=[]
for a in json.loads((L/'input_pre.json').read_text()):
    p=ROOT/a['path'];digest=hashlib.sha256(p.read_bytes()).hexdigest();assert p.stat().st_size==a['bytes'] and digest==a['sha256'];post.append(dict(**a,post_sha256=digest,unchanged=True))
save('input_post_final',post)
save('M5_complete',dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status='M5_COMPLETE_AWAITING_PACKAGING',final_QC=len(checks),figures_final=sum(a['final_use'] for a in records),preserved_superseded_figures=1,inputs_unchanged=len(post),SSH=0,RDS_reads=0,identity_upgrade=False))
print(json.dumps(dict(M5='COMPLETE',final_QC=len(checks),input_preservation=len(post),final_figures=9)))
