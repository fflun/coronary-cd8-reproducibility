"""Additional boundary/rank/normalization checks; no new biological analyses."""
import json,math,statistics
from collections import defaultdict
from MA_ID_ADT_EXPLORATORY_01_prepare_v1 import ROOT,RUN,read,write,tr,views,MARKERS
T=RUN/'tables';checks=[]
def ck(n,v):checks.append(dict(check=n,passed=bool(v)));assert v,n
roles=read(T/'cell_role_prelock.csv');rm={r['cell_key']:r for r in roles};v={(r['cell_key'],r['marker']):r for r in read(T/'cell_protein_values.csv')}
def num(x):return None if x in ['NA',''] else float(x)
members=defaultdict(list)
for r in read(T/'comparison_membership.csv'):
    if r['role']=='reference':
        c=rm[r['cell_key']];ck('frozen ref query '+r['cell_key']+r['comparison'],tr(c['target']) is False and views(c)[r['comparison'][-1]] is True)
        members[(r['pool'],r['library'],r['comparison'])].append(r['cell_key'])
for r in read(T/'cell_reference_empirical_ranks.csv'):
    ref=members[(r['pool'],r['library'],r['comparison'])];x=num(r['value']);ys=[num(v[(k,r['marker'])][r['scale']]) for k in ref];ys=[y for y in ys if y is not None]
    if len(ys)>=2:
        expected=(sum(y<x for y in ys)+sum(y==x for y in ys)/2)/len(ys);ck('midrank exact',abs(float(r['empirical_midrank_fraction'])-expected)<1e-12)
    else:ck('sparse ranks NA',r['empirical_midrank_fraction']=='NA')
ck('tie fixture midrank',(sum(y<2 for y in [1,2,2,3])+.5*sum(y==2 for y in [1,2,2,3]))/4==.5)
ck('CLR zero fixture',(math.log1p(0)-(math.log1p(0)+math.log1p(3))/2)==-math.log(4)/2)
boundary=['original_mixed','original_ambient','NK_boundary_high','innate_like_boundary_high','myeloid_boundary_high','CD4_Treg_boundary_high','IFN_response_high','IEG_stress_high','cycling_high']
for r in read(T/'boundary_sensitivity.csv'):
    remove=r['boundary_view'].replace('EXCLUDE_TRUE_','');cc=[c for c in roles if c['cohort']==r['cohort'] and c['registered_unit']==r['pool'] and c['library']==r['library'] and tr(c['entry_conflict']) is False]
    cc=[c for c in cc if not any(tr(c[k]) is True for k in boundary)] if remove=='ANY_KNOWN_OLD_BOUNDARY' else [c for c in cc if tr(c[remove]) is not True]
    tar=[c for c in cc if tr(c['target']) is True];ref=[c for c in cc if tr(c['target']) is False and tr(c['view_'+r['comparison'][-1]]) is True]
    a=[num(v[(c['cell_key'],r['marker'])][r['scale']]) for c in tar];b=[num(v[(c['cell_key'],r['marker'])][r['scale']]) for c in ref];a=[x for x in a if x is not None];b=[x for x in b if x is not None]
    exp=statistics.median(a)-statistics.median(b) if a and b else None
    ck('boundary counts and medians',len(tar)==int(r['n_target']) and len(ref)==int(r['n_reference']) and (r['median_difference']=='NA' if exp is None else abs(float(r['median_difference'])-exp)<1e-11))
panel=[]
for r in read(ROOT/'results/tables/MA-L1_feature_inventory_v1.csv'):
    panel.append(dict(**r,scope='EXCLUDED_HTO' if r['feature_id'].startswith('Hashtag') else 'FOCAL_OR_LINEAGE_PROTEIN_VALUES' if r['feature_id'] in MARKERS else 'NORMALIZATION_DENOMINATOR_ONLY',RNA_value_read=False))
write(T/'panel_read_scope.csv',panel)
write(T/'final_formula_QA.csv',checks)
print(json.dumps(dict(checks=len(checks),passed=True)))
