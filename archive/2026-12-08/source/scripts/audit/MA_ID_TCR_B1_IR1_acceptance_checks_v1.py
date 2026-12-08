"""Controller verifies sealed run02 tables; never reruns pipeline or opens ZIP records."""
from pathlib import Path
import csv,json,hashlib,collections,itertools
R=Path(__file__).resolve().parents[2];O=R/'results/MA_ID_TCR_B1_v1/run02';P=R/'results/MA_ID_TCR_B1_v1/run01'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
checks=[]
def ck(n,b):checks.append({'check':n,'pass':bool(b)});assert b,n
def tr(x):return True if str(x).upper() in {'TRUE','1'} else False if str(x).upper() in {'FALSE','0'} else None
def null(x):return str(x).strip().upper() in {'','NA','N/A','NAN','NULL','NONE'}
s=json.loads((O/'execution_seal.json').read_text());m=rows(O/'output_manifest.csv')
ck('49 output hash bytes seal',len(m)==49 and sha(O/'output_manifest.csv')==s['manifest_sha256'] and all(Path(x['path']).stat().st_size==int(x['bytes']) and sha(Path(x['path']))==x['sha256'] for x in m))
post=rows(O/'input_pre_post.csv')
ck('47 records 43 paths unchanged',len(post)==47 and len({x['path'] for x in post})==43 and all(x['pre_sha256']==x['post_sha256']==sha(Path(x['path'])) and x['pre_bytes']==x['post_bytes'] for x in post))
par=rows(O/'ir1_parent_run01_preservation.csv')
ck('16 failed artifacts preserved',len(par)==16 and all(sha(Path(x['path']))==x['sha256'] for x in par))
ck('three RNA prelocks preserved',all(sha(O/n)==sha(P/n) for n in ['rna_state_contract.csv','rna_state_prelock.csv','rna_canonical_hash.csv']))
ck('active sealed log',sha(O/'active.log')==sha(O/'sealed.log'))
g=rows(O/'ir1_source_key_precheck.csv');sm=rows(O/'ir1_source_key_precheck_summary.csv')[0]
ck('961 key precheck seal',len(g)==961 and len({x['cell_key'] for x in g})==426 and all(tr(x['matched']) for x in g) and sha(O/'ir1_source_key_precheck.csv')==sm['source_key_sha256'])
log=(O/'active.log').read_text(encoding='utf-8')
ck('key gate precedes recorded molecular completion',log.index('IR2 all961')<log.index('B1/B2 complete'))
ct=rows(O/'receptor_contig_qc.csv');c=rows(O/'receptor_cell_qc.csv');by=collections.defaultdict(list)
for r in ct:by[r['cell_key']].append(r)
ck('961 records 426 cells retained',len(ct)==961 and len(by)==426 and len({(x['archive_member'],x['member_row_number']) for x in ct})==961)
for r in ct:
    fs=[tr(r[f]) for f in ['is_cell','high_confidence','productive','full_length']]
    q=False if False in fs else None if None in fs else True
    assert tr(r['Q'])==q
ck('strict flags Q 753 177 31',collections.Counter(tr(x['Q']) for x in ct)=={True:753,False:177,None:31})
ck('566 unique cells mapping frozen',len(c)==len({x['cell_key'] for x in c})==566 and collections.Counter(x['mapping_status'] for x in c)=={'MAPPED_EXACT':426,'NO_EXACT_RECORD_TECHNICAL_ZERO':93,'NOT_EVALUATED_NAMESPACE_UNRESOLVED':47})
expected={'QC_PAIRED_AB_CONFIGURATION':273,'SINGLE_CHAIN':97,'MULTICHAIN_2A1B':10,'MULTICHAIN_AMBIGUOUS':12,'RECEPTOR_QC_UNRESOLVED':30,'NON_AB_OR_MIXED_RECEPTOR_BOUNDARY':1,'NO_QUALIFIED_RECEPTOR_DETECTED_IN_FILE':3,'NO_TECHNICAL_RECORD':93,'NOT_EVALUATED_NAMESPACE':47}
ck('receptor statuses count',collections.Counter(x['receptor_status'] for x in c)==expected)
for x in c:
    if x['mapping_status']!='MAPPED_EXACT':
        assert all(null(x[k]) for k in ['n_Q','primary_eligible','source_assigned_clonotype_group']);continue
    q=[r for r in by[x['cell_key']] if tr(r['Q']) is True]
    cnt=collections.Counter(r['chain_normalized'] for r in q)
    unknown=any(tr(r['Q']) is None or (tr(r['Q']) is True and null(r['chain_normalized'])) for r in by[x['cell_key']])
    conflict=any(tr(r['chain_gene_conflict']) is True for r in q)
    status='RECEPTOR_QC_UNRESOLVED' if unknown else 'CHAIN_GENE_CONFLICT' if conflict else 'NO_QUALIFIED_RECEPTOR_DETECTED_IN_FILE' if not q else 'NON_AB_OR_MIXED_RECEPTOR_BOUNDARY' if set(cnt)-{'TRA','TRB'} else 'QC_PAIRED_AB_CONFIGURATION' if cnt=={'TRA':1,'TRB':1} else 'SINGLE_CHAIN' if cnt in [{'TRA':1},{'TRB':1}] else 'MULTICHAIN_2A1B' if cnt=={'TRA':2,'TRB':1} else 'MULTICHAIN_AMBIGUOUS'
    assert status==x['receptor_status']
    ids={r['raw_clonotype_id'] for r in by[x['cell_key']] if not null(r['raw_clonotype_id'])}
    eligible=status=='QC_PAIRED_AB_CONFIGURATION' and len(ids)==1 and all(not null(r['raw_clonotype_id']) for r in q)
    assert eligible==(tr(x['primary_eligible']) is True)
ck('cell configurations recomputed and missing NA',True)
primary=[x for x in c if tr(x['primary_eligible']) is True];gr=collections.defaultdict(list)
for x in primary:gr[x['source_assigned_clonotype_group']].append(x)
st=rows(O/'source_clonotype_group_summary.csv');gi={x['source_assigned_clonotype_group']:x for x in st}
ck('273 primary 214 groups 186 single 28 multiple',len(primary)==273 and len(gr)==len(st)==214 and sum(len(v)==1 for v in gr.values())==186 and sum(len(v)>1 for v in gr.values())==28)
for gid,ls in gr.items():
    assert int(gi[gid]['observed_size'])==len(ls)
    assert len({x['source_library_namespace'] for x in ls})==1
    assert all(gid.startswith(x['source_library_namespace']+'::') for x in ls)
    sigs=[]
    for x in ls:sigs.append(tuple(sorted((z['chain_normalized'],z['v_gene'],z['j_gene']) for z in by[x['cell_key']] if tr(z['Q']) is True)))
    assert (len(set(sigs))>1)==(gi[gid]['VJ_status']=='SOURCE_GROUP_HETEROGENEOUS')
ck('two VJ heterogeneous groups',sum(x['VJ_status']=='SOURCE_GROUP_HETEROGENEOUS' for x in st)==2)
rna=rows(O/'rna_state_prelock.csv');rd={x['cell_key']:x for x in rna}
ck('RNA fields unchanged',all(all(x[k]==v for k,v in rd[x['cell_key']].items()) for x in c))
j=rows(O/'Wang8_joint_cell_evidence.csv');jp=[x for x in j if tr(x['primary_eligible']) is True]
ck('fixed Wang8 and receptor statuses',len(j)==8 and {x['cell_key'] for x in j}=={x['cell_key'] for x in rna if tr(x['joint_flag']) is True} and collections.Counter(x['receptor_status'] for x in j)=={'QC_PAIRED_AB_CONFIGURATION':5,'SINGLE_CHAIN':1,'MULTICHAIN_AMBIGUOUS':1,'NO_TECHNICAL_RECORD':1})
ck('joint size4 single 1 double nonprimaryNA',collections.Counter(x['primary_observed_group_size'] for x in jp)=={'1':4,'2':1} and all(null(x['primary_observed_group_size']) and null(x['primary_observed_expanded']) for x in j if tr(x['primary_eligible']) is not True))
pairs=['J-N','J-M','J-A','J-T','J-C','M-A','M-T']
def event(ls,pair):
    a,b=pair.split('-');l=[x for x in ls if tr(x['view_'+a]) is True];r=[x for x in ls if tr(x['view_'+b]) is True]
    allpairs=[(x,y) for x in l for y in r if x['cell_key']!=y['cell_key']]
    sep=[(x,y) for x,y in allpairs if tr(x['view_'+b]) is False and tr(y['view_'+a]) is False]
    unknown=[(x,y) for x,y in allpairs if tr(x['view_'+b]) is None or tr(y['view_'+a]) is None]
    return 'state-separated' if sep else 'unknown-boundary' if unknown else 'overlap-only' if allpairs else 'NO_DISTINCT_CELL_EVENT'
ev=rows(O/'cross_state_event_evidence.csv');pe={(x['source_group'],x['pair']):x for x in ev if x['view']=='primary'}
ck('primary events rebuilt',len(pe)==214*7 and all(event(ls,p)==pe[(gid,p)]['event_type'] for gid,ls in gr.items() for p in pairs))
ck('no J event in all15 views',len({x['view'] for x in ev})==15 and all(x['event_type']=='NO_DISTINCT_CELL_EVENT' for x in ev if x['pair'].startswith('J-')))
sep=[x for x in ev if x['view']=='primary' and x['event_type']=='state-separated' and tr(x['gene_comparable']) is True]
ck('MA3 groups2 units MT1 unit',len([x for x in sep if x['pair']=='M-A'])==3 and len({x['registered_unit'] for x in sep if x['pair']=='M-A'})==2 and len([x for x in sep if x['pair']=='M-T'])==1)
sens=rows(O/'unit_clone_sensitivity.csv');gate=rows(O/'pair_robustness_gate.csv')
ck('15 fixed sensitivity views',len(sens)==15*7)
ss={x['view']:x for x in sens if x['pair']=='J-A'}
ck('comparable group view291 background264 eligible',int(ss['exclude_heterogeneous_or_missing_gene_groups']['n_retained_Wang_CD8'])==291 and int(ss['exclude_heterogeneous_or_missing_gene_groups']['n_primary_or_sensitivity_cells'])==264)
ck('Wang70 exclusion237 and dual283',int(ss['exclude_Wang70']['n_primary_or_sensitivity_cells'])==237 and int(ss['include_2A1B']['n_primary_or_sensitivity_cells'])==283)
for z in gate:
    p=z['pair']
    def relevant(v):return [x for x in ev if x['view']==v and x['pair']==p and x['event_type']=='state-separated' and tr(x['gene_comparable']) is True]
    prs=relevant('primary');leave=relevant('leave_out_Wang_ATLO_b3_T_ATLO_mouse3')
    robust=len(prs)>=2 and len({x['registered_unit'] for x in prs})>=2 and bool(relevant('remove_global_max_primary_groups')) and bool(leave) and any(tr(x['known_confounder_false_pair']) is True for x in relevant('exclude_known_IFN_IEG_cycling'))
    assert tr(z['nonstress_robust'])==robust
ck('robustness gates rebuilt',True)
grades=rows(O/'evidence_grade_target_readiness.csv')
ck('no identity upgrade',all(x['TARGET_IDENTITY']=='NOT_ESTABLISHED' and tr(x['TPEX_READY']) is False for x in grades))
qc=rows(O/'qc_checks.csv');iq=rows(O/'independent_QA.csv')
ck('7702 assertions and 3902formula checks allPASS',len(qc)==7702 and len(iq)==3902 and all(tr(x['passed']) is True for x in qc+iq))
out={'task':'MA-ID-TCR-B1-IR1/run02','checks':checks,'review_scope':'existing tables and static code, no task rerun or raw ZIP record read','verdict':'ACCEPT WITH LIMITATIONS / NO ADDITIONAL TARGET DISCRIMINATION','downstream_authorized':False}
with (R/'results/tables/MA-ID-TCR-B1_controller_checks_v1.json').open('x',encoding='utf-8') as f:json.dump(out,f,indent=2)
print(json.dumps({'checks_passed':len(checks),'verdict':out['verdict']}))
