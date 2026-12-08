"""Independent arithmetic/key checks on delivered outputs; no model or RDS read."""
import csv, hashlib, json, math, statistics
from pathlib import Path
import HUMAN_GSE253903_C1_reference_composition_transport_v1 as c

R=c.RUN; A=R/'remote/analysis'; T=A/'tables'
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def num(x):return float(x) if x not in ('NA','','NaN') else math.nan
def yes(x):return str(x).lower()=='true'
def near(a,b,tol=1e-9):return (math.isnan(a) and math.isnan(b)) or abs(a-b)<=tol*max(1,abs(a),abs(b))
checks=[]
def check(name,ok,detail=''):
    checks.append(dict(check=name,pass_=bool(ok),detail=detail))
    if not ok:raise AssertionError(name)

cfg=json.loads((R/'inputs.json').read_text(encoding='utf-8'));rec=json.loads((A/'receipt.json').read_text(encoding='utf-8'))
for x in cfg['scientific_inputs']:
    p=c.t.ROOT/x['path'];check('local_input_unchanged:'+p.name,p.stat().st_size==x['bytes'] and c.t.sha(p)==x['sha256'])
meta=rows(c.t.ROOT/'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_analysis_metadata_sidecar_v1.csv')
check('core_and_memberships',len(meta)==2698 and len({x['cell_key'] for x in meta})==2698 and sum(yes(x['is_A']) for x in meta)==90 and sum(yes(x['is_B']) for x in meta)==222)
yieldmap={x['patient_unit_id']:x for x in rows(T/'six_patient_denominators.csv')}
balance={(x['patient_unit_id'],x['variable']):x for x in rows(T/'depth_balance.csv')}
cells={x['cell_key']:x for x in rows(T/'cell_analysis_eligibility.csv')}
depth_total=0;passing=0
for p in cfg['patients']:
    pt=p['patient_unit_id'];group=[x for x in meta if x['patient_unit_id']==pt and x['cluster']=='1']
    ab=[x for x in group if yes(x['is_AB'])];u=[x for x in group if x['exploratory_layer']=='U_unresolved_pattern']
    check('counts:'+pt,len(ab)==p['candidate_AB'] and len(u)==p['U_reference'])
    inside=[]
    for a in ab:
        ok=all(min(float(z[v]) for z in u)<=float(a[v])<=max(float(z[v]) for z in u) for v in ['nCount','nFeature'])
        inside.append(ok);check('depth_cell:'+a['cell_key'],yes(cells[a['cell_key']]['S_depth_eligible'])==ok)
    n=sum(inside);depth_total+=n;passing+=int(n>=5 and len(u)>=10)
    check('depth_count:'+pt,n==int(yieldmap[pt]['S_depth_AB']))
    for v in ['nCount','nFeature']:
        a=[math.log1p(float(x[v])) for x in ab];b=[math.log1p(float(x[v])) for x in u]
        den=math.sqrt((statistics.variance(a)+statistics.variance(b))/2)
        smd=(statistics.mean(a)-statistics.mean(b))/den if den else math.nan
        check('SMD:'+pt+':'+v,near(smd,num(balance[(pt,'log1p_'+v)]['SMD'])))
check('depth_branch_rule',rec['S_depth_evaluable']==(passing==6) and rec['S_depth_candidate']==depth_total)
cmp=rows(T/'all853_reference_composition_comparison.csv')
oldbase=c.t.ROOT/'results/HUMAN_GSE253903_PATIENT_STATE_FUNCTION_01_v1/run01/remote/analysis'
old={x['feature_id']:x for x in rows(oldbase/'workers/LOO_5/all_gene_effects.csv')}
mainold={x['feature_id']:x for x in rows(oldbase/'primary/all_gene_effects.csv')}
check('853_unique',len(cmp)==853 and len({x['feature_id'] for x in cmp})==853)
check('fixed19_33',sum(yes(x['old_19_report_flag']) for x in cmp)==19 and sum(yes(x['old_33_FDR_flag']) for x in cmp)==33)
for label in ['U_primary']+(['S_depth'] if rec['S_depth_evaluable'] else []):
    effects=rows(A/'models'/label/'all_gene_effects.csv')
    valid=[x for x in effects if yes(x['fixed_nondefinition_family']) and yes(x['estimable'])]
    valid.sort(key=lambda x:num(x['PValue']))
    adj=[0.]*len(valid);tail=1.
    for j in range(len(valid)-1,-1,-1):tail=min(tail,num(valid[j]['PValue'])*853/(j+1));adj[j]=tail
    check('BH853:'+label,all(near(num(x['FDR']),a) for x,a in zip(valid,adj)))
    check('no_definition_P:'+label,all(x['PValue']=='NA' and x['FDR']=='NA' for x in effects if yes(x['definition_related'])))
    dm=rows(A/'models'/label/'design_matrix.csv');check('12_libraries:'+label,len(dm)==12)
    check('candidate_sign_column:'+label,all(int(x['candidate_statusCandidate'])==int(x['library_id'].endswith('__Candidate')) for x in dm))
long=rows(T/'patient_effect_direction_comparison.csv')
check('6x853_patient_effect_rows',len(long)==6*853)
for x in cmp:
    baseline=old[x['feature_id']];original=mainold[x['feature_id']]
    check('old_baseline_exact:'+x['feature_id'],near(num(x['old_six_logFC']),num(baseline['logFC'])) and near(num(x['old_six_FDR']),num(baseline['FDR'])))
    check('old_flags_exact:'+x['feature_id'],yes(x['old_19_report_flag'])==yes(original['report_flag']) and yes(x['old_33_FDR_flag'])==(num(original['FDR'])<.05))
    check('delta:'+x['feature_id'],near(num(x['change_U_minus_old']),num(x['U_logFC'])-num(x['old_six_logFC'])))
    l=[z for z in long if z['feature_id']==x['feature_id']]
    sign=lambda v:(v>0)-(v<0)
    n=sum(sign(num(z['U_delta']))==sign(num(x['U_logFC'])) for z in l if math.isfinite(num(z['U_delta'])) and math.isfinite(num(x['U_logFC'])))
    check('patient_direction:'+x['feature_id'],n==int(x['patient_direction_agree_n']))
check('STATUS_unchanged',c.t.sha(c.t.ROOT/'STATUS.md')==c.t.sha(R/'STATUS.md.start_snapshot'))
for x in rows(A/'depth_gate_seal.csv'):check('depth_seal:'+x['path'],c.t.sha(A/x['path'])==x['sha256'])
out=dict(status='PASS_INDEPENDENT_ARITHMETIC_AND_KEY_CHECKS',checks_n=len(checks),checks=checks,model_refitted=False,RDS_read=False,depth_eligible_patients=passing,depth_candidate_n=depth_total)
c.t.save(R/'independent_numeric_validation_v2.json',out)
print(json.dumps({k:v for k,v in out.items() if k!='checks'},indent=2))
