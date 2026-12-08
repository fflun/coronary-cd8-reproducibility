"""Independent formula QA of completed tables; does not reread molecular archive."""
import csv,json,itertools,hashlib
from pathlib import Path
from collections import Counter,defaultdict
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/MA_ID_TCR_B1_v1/run02'
def read(n):
    with (RUN/n).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def tr(x):return True if str(x).upper() in ['TRUE','1'] else False if str(x).upper() in ['FALSE','0'] else None
checks=[]
def ck(n,v):
    checks.append(dict(check=n,passed=bool(v),kind='independent_formula_QA'))
    assert v,n
cells=read('receptor_cell_qc.csv');contigs=read('receptor_contig_qc.csv');cm={r['cell_key']:r for r in cells};gs=read('source_clonotype_group_summary.csv');gm={r['source_assigned_clonotype_group']:r for r in gs};gg=defaultdict(list)
for c in cells:
    if tr(c['primary_eligible']) is True:gg[c['source_assigned_clonotype_group']].append(c)
ck('cell universe566',len(cm)==len(cells)==566)
ck('unique source records961',len(contigs)==len({(r['archive_member'],r['member_row_number']) for r in contigs})==961)
ck('mapping42693 47',Counter(r['mapping_status'] for r in cells)==Counter(MAPPED_EXACT=426,NO_EXACT_RECORD_TECHNICAL_ZERO=93,NOT_EVALUATED_NAMESPACE_UNRESOLVED=47))
ck('group-cell sum',sum(int(g['observed_size']) for g in gs)==sum(len(c) for c in gg.values()))
for g,c in gg.items():
    ck('group count '+g,int(gm[g]['observed_size'])==len({r['cell_key'] for r in c}))
    sigs=set();missing=False
    for cell in c:
        rows=[r for r in contigs if r['cell_key']==cell['cell_key'] and tr(r['Q']) is True]
        ck('primary exact two '+cell['cell_key'],len(rows)==2 and Counter(r['chain_normalized'] for r in rows)==Counter(TRA=1,TRB=1))
        ck('primary same ID '+cell['cell_key'],len({r['raw_clonotype_id'] for r in rows})==1)
        sigs.add(tuple(sorted((r['chain_normalized'],r['v_gene'],r['j_gene']) for r in rows)))
    ck('group heterogeneity '+g,(gm[g]['VJ_status']=='SOURCE_GROUP_HETEROGENEOUS')==(len(sigs)>1))
for e in read('cross_state_event_evidence.csv'):
    if e['event_type']=='NO_DISTINCT_CELL_EVENT':continue
    a,z=e['pair'].split('-');l=cm[e['witness_left']];r=cm[e['witness_right']]
    ck('distinct witness '+e['view']+e['source_group']+e['pair'],l['cell_key']!=r['cell_key'] and l['source_assigned_clonotype_group']==r['source_assigned_clonotype_group']==e['source_group'] and tr(l['view_'+a]) is True and tr(r['view_'+z]) is True)
    if e['event_type']=='state-separated':ck('exclusive witness '+e['view']+e['source_group']+e['pair'],tr(l['view_'+z]) is False and tr(r['view_'+a]) is False)
    if tr(e['known_confounder_false_pair']) is True:
        ck('clean witness '+e['view']+e['source_group']+e['pair'],all(tr(cm[k][f]) is False for k in [e['clean_witness_left'],e['clean_witness_right']] for f in ['IEG_stress_high','IFN_response_high','cycling_high']))
for e in read('cross_state_event_evidence.csv'):
    if e['view']!='primary':continue
    c=gg[e['source_group']];a,z=e['pair'].split('-')
    pairs=[(l,r) for l in c for r in c if l['cell_key']!=r['cell_key'] and tr(l['view_'+a]) is True and tr(r['view_'+z]) is True]
    separated=any(tr(l['view_'+z]) is False and tr(r['view_'+a]) is False for l,r in pairs)
    unknown=any(tr(l['view_'+z]) is None or tr(r['view_'+a]) is None for l,r in pairs)
    expected='state-separated' if separated else 'unknown-boundary' if unknown else 'overlap-only' if pairs else 'NO_DISTINCT_CELL_EVENT'
    ck('exhaustive primary event '+e['source_group']+e['pair'],e['event_type']==expected)
jj=read('Wang8_joint_cell_evidence.csv');ck('8joint preserve',len(jj)==8 and {r['cell_key'] for r in jj}=={r['cell_key'] for r in cells if tr(r['joint_flag']) is True})
for j in jj:
    if tr(j['primary_eligible']) is not True:ck('nonprimary joint unknown size '+j['cell_key'],j['primary_observed_group_size']=='NA' and j['primary_observed_expanded']=='NA')
    else:ck('joint other cells no self '+j['cell_key'],j['cell_key'] not in json.loads(j['other_primary_group_cell_keys']) and len(json.loads(j['other_primary_group_cell_keys']))==int(j['primary_observed_group_size'])-1)
ck('15 sensitivity views',len({r['view'] for r in read('unit_clone_sensitivity.csv')})==15)
evs=read('cross_state_event_evidence.csv')
for s in read('unit_clone_sensitivity.csv'):
    ee=[e for e in evs if e['view']==s['view'] and e['pair']==s['pair']];sep=[e for e in ee if e['event_type']=='state-separated']
    ck('sensitivity counts '+s['view']+s['pair'],int(s['n_source_groups'])==len(ee) and (s['n_state_separated_groups']=='NA' if not ee else int(s['n_state_separated_groups'])==len(sep)))
for r in read('evidence_grade_target_readiness.csv'):ck('identity ceiling '+r['scope']+r['scope_id']+r['interpretation'],r['TARGET_IDENTITY']=='NOT_ESTABLISHED' and tr(r['TPEX_READY']) is False)
with (RUN/'independent_QA.csv').open('x',encoding='utf-8',newline='') as f:
    w=csv.DictWriter(f,fieldnames=['check','passed','kind']);w.writeheader();w.writerows(checks)
print(json.dumps(dict(checks=len(checks),passed=all(r['passed'] for r in checks))))
