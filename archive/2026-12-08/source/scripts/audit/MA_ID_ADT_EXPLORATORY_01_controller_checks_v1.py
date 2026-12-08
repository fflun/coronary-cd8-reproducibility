"""Bounded, independent review of sealed outputs; no expression extraction or analysis rerun."""
import csv, hashlib, json, math, statistics
from pathlib import Path
from collections import Counter, defaultdict

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'results/MA_ID_ADT_EXPLORATORY_01_v1/run01'
def read(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def tab(n):return read(RUN/'tables'/f'{n}.csv')
def sha(p):return hashlib.file_digest(Path(p).open('rb'),'sha256').hexdigest()
def yes(x):return str(x).lower()=='true'
def num(x):return None if x in ('NA','','None') else float(x)
checks={}
def check(n,v):
    checks[n]=bool(v)
    assert v,n
manifest=read(RUN/'output_manifest.csv')
check('56_outputs_hash_bytes',len(manifest)==56 and all(Path(r['path']).stat().st_size==int(r['bytes']) and sha(r['path'])==r['sha256'] for r in manifest))
seal=json.loads((RUN/'execution_seal.json').read_text())
check('execution_seal_manifest',sha(RUN/'output_manifest.csv')==seal['manifest_sha256'])
inputs=tab('input_pre_post')
check('18_input_pre_post_current',len(inputs)==18 and all(r['sha256']==r['post_sha256']==sha(r['path']) and int(r['bytes'])==int(r['post_bytes'])==Path(r['path']).stat().st_size for r in inputs))
check('taskbook_frozen',sha(ROOT/'reports/tasks/MA-ID-ADT-EXPLORATORY-01_executor_task_v1.md')=='2b8afe08734d351942762f697823bd2d5565b19e0f988f1020786584ec8966d5')
roles=tab('cell_role_prelock'); rm={r['cell_key']:r for r in roles}
layer=read(ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/layer_membership_v1.csv');lm={r['cell_key']:r for r in layer}
check('1757_315_15_13',len(lm)==1757 and sum(yes(r['L2_memory_preserving_exploratory']) for r in layer)==315 and sum(yes(r['L3_memory_checkpoint_context']) for r in layer)==15 and sum(yes(r['old_joint_unchanged']) for r in layer)==13)
check('607_unique_roles_106_2',len(roles)==len(rm)==607 and sum(yes(r['target']) for r in roles)==106 and sum(yes(r['joint_flag']) for r in roles)==2)
check('target_frozen_overlay',all(yes(r['target'])==yes(lm[k]['L2_entry_conflict_free']) and yes(r['L2'])==yes(lm[k]['L2_memory_preserving_exploratory']) for k,r in rm.items()))
values=tab('cell_protein_values');vi={(r['cell_key'],r['marker']):r for r in values}
check('9105_unique_values',len(values)==len(vi)==9105)
check('F7_TCRgd_163_NA',sum(r['library']=='F7' and r['marker']=='TCRgd' and r['measurement_status']=='NOT_MEASURED' and all(num(r[s]) is None for s in ['count','log1p','CLR']) for r in values)==163)
check('frozen_log_CLR_formula',all(r['measurement_status']=='NOT_MEASURED' or (math.isclose(float(r['log1p']),math.log1p(float(r['count'])),abs_tol=1e-12) and math.isclose(float(r['CLR']),float(r['log1p'])-float(r['CLR_denominator_mean_log1p']),abs_tol=1e-12)) for r in values))
fields=['cohort','pool','tissue','library','mode','comparison']
members=defaultdict(lambda:defaultdict(list))
for r in tab('comparison_membership'):members[tuple(r[f] for f in fields)][r['role']].append(r['cell_key'])
for key,dd in members.items():
    check('membership_'+str(key),not set(dd['target'])&set(dd['reference']) and all(not yes(rm[k]['entry_conflict']) for kk in dd.values() for k in kk) and all(not yes(rm[k]['L2']) for k in dd['reference']) and all(rm[k]['registered_unit']==key[1] for kk in dd.values() for k in kk))
comparisons=tab('same_pool_comparisons')
valid=True
for r in comparisons:
    dd=members[tuple(r[f] for f in fields)]
    med={}
    for role in ['target','reference']:
        xs=[num(vi[(k,r['marker'])][r['scale']]) for k in dd[role]]; xs=[x for x in xs if x is not None]
        med[role]=statistics.median(xs) if xs else None
        saved=num(r[role+'_median'])
        valid &= saved==med[role] if saved is None or med[role] is None else math.isclose(saved,med[role],abs_tol=1e-12)
    delta=med['target']-med['reference'] if all(v is not None for v in med.values()) else None
    valid &= num(r['median_difference'])==delta if delta is None else math.isclose(num(r['median_difference']),delta,abs_tol=1e-12)
check('2772_medians_independent_reconciliation',len(comparisons)==2772 and valid)
av=tab('target_reference_availability')
counts=Counter((r['mode'],r['status']) for r in av)
check('93_39_comparisons_71_34_evaluable',sum(r['mode']=='SAME_POOL_SAME_LIBRARY' for r in av)==93 and sum(r['mode']=='SAME_POOL_SAME_LIBRARY' and yes(r['evaluable']) for r in av)==71 and sum(r['mode']=='SAME_POOL_LANE_MERGED_DESCRIPTIVE' for r in av)==39 and sum(r['mode']=='SAME_POOL_LANE_MERGED_DESCRIPTIVE' and yes(r['evaluable']) for r in av)==34)
ns=tab('normalization_sensitivity')
check('735_evaluable_249_not_all_same',sum(r['direction_agreement']!='NA' for r in ns)==735 and sum(r['direction_agreement']=='False' for r in ns)==249)
check('85_lane_sensitive',sum(r['status']=='TECHNICAL_LANE_SENSITIVE' for r in tab('lane_sensitivity'))==85)
check('single_reference_rank_NA',all(num(r['empirical_midrank_fraction']) is None for r in tab('cell_reference_empirical_ranks') if int(r['n_reference_measured'])<2))
joint=[r for r in roles if yes(r['joint_flag'])]
check('joint2_CD279_count_zero',all(num(vi[(r['cell_key'],'CD279')]['count'])==0 for r in joint))
h3=[r for r in roles if r['cohort']=='Slenders2022' and r['registered_unit'].endswith('Hashtag3') and yes(r['target'])]
details=[dict(cell_key=r['cell_key'],**{m:num(vi[(r['cell_key'],m)]['count']) for m in ['CD279','CD62L','CD127']}) for r in h3]
grades=tab('evidence_grade_interpretive_overlay')
check('no_identity_upgrade',all(r['TARGET_IDENTITY']=='NOT_ESTABLISHED' and not yes(r['TPEX_READY']) for r in grades))
result={'task':'MA-ID-ADT-EXPLORATORY-01','review_date':'2026-09-09','all_pass':all(checks.values()),'checks':checks,'h3_individual_counts':details,'joint_cell_keys':[r['cell_key'] for r in joint],'comparison_counts':{str(k):v for k,v in counts.items()},'qualitative_grades':dict(Counter(r['final_descriptive_evidence_grade'] for r in grades)),'scope':'Finite sealed-output arithmetic and boundary review; raw matrices and main analysis not rerun; no RDS read.'}
out=ROOT/'results/tables/MA-ID-ADT-EXPLORATORY-01_controller_checks_v1.json'
with out.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,ensure_ascii=False)
print(json.dumps(result,ensure_ascii=False,indent=2))
