"""Independent arithmetic/key checks over existing delivery; never reruns science."""
import csv,json,collections,statistics,math,os,time
from pathlib import Path
from HUMAN_TPEX_CLUSTER_REVIEW_01_closeout_tables01 import ROOT,RUN,T,sha,js,now,out
def rows(p):
    with Path(p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def main():
    start=now();checks=[]
    def check(name,ok,detail):checks.append(dict(check=name,passed=bool(ok),detail=str(detail)))
    a=rows(T/'descriptive_anchor.csv');keys=[r['barcode'] for r in a];am={r['barcode']:r for r in a}
    check('16323_unique_barcodes',len(keys)==len(set(keys))==16323,len(keys))
    counts=collections.Counter(r['cluster'] for r in a);check('11_clusters',set(counts)==set(map(str,range(11))),dict(counts))
    unknown=sum(r['working_unit_id'] in ('','NA') for r in a);check('unknown_units_preserved',unknown==2611,unknown)
    # Independent csv + statistics median/IQR interpolation; original 35 measurements, no new rank/program.
    state=rows(ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv')
    bio=rows(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/new_axis_cell_scores.csv')
    dm=rows(T/'existing_program_cluster_distributions.csv');features={r['feature'] for r in dm}
    vals=collections.defaultdict(list)
    for source in (state,bio):
        for r in source:
            for feat in features.intersection(r):vals[(am[r['barcode']]['cluster'],feat)].append(float(r[feat]))
    def quantile(x,p):
        z=sorted(x);loc=(len(z)-1)*p;i=math.floor(loc);j=math.ceil(loc);return z[i]+(z[j]-z[i])*(loc-i)
    for r in dm:
        v=vals[(r['cluster'],r['feature'])]
        calc={'median':statistics.median(v),'mean':statistics.fmean(v),'q25':quantile(v,.25),'q75':quantile(v,.75),'minimum':min(v),'maximum':max(v),'observed_value_zero_n':sum(x==0 for x in v)}
        good=len(v)==int(r['n_total'])==int(r['n_measured']) and int(r['n_missing'])==0 and all(math.isclose(calc[k],float(r[k]),abs_tol=1e-10,rel_tol=1e-10) for k in calc)
        check('existing_distribution_'+r['cluster']+'_'+r['feature'],good,'Independent CSV/statistics check; no score recomputation')
    for r in rows(T/'source_concentration.csv'):
        cl=r['cluster'];g=[x for x in a if x['cluster']==cl];ds=collections.Counter(x['dataset'] for x in g)
        units=collections.Counter((x['dataset'],x['working_unit_id']) for x in g if x['working_unit_id'] not in ('','NA'))
        good=int(r['n_cells'])==len(g) and int(r['largest_dataset_n'])==max(ds.values()) and ds[r['largest_dataset']]==max(ds.values()) and int(r['known_units'])==len(units) and int(r['largest_known_unit_n'])==max(units.values())
        good=good and math.isclose(float(r['largest_dataset_fraction']),max(ds.values())/len(g),abs_tol=1e-12)
        check('source_concentration_C'+cl,good,'Reconstructed from current descriptive anchor')
    # Stream 620274 keys; retain zero separately, never use value presence as identity positivity.
    percell=collections.defaultdict(set);status=collections.Counter();proteins=set();layers=set();seen=set();duplicate=0
    with (T/'ADT_whole_atlas_existing_coverage.csv').open(encoding='utf-8',newline='') as f:
        for r in csv.DictReader(f):
            key=(r['barcode'],r['source_feature'],r['layer_kind']);duplicate+=key in seen;seen.add(key)
            proteins.add(r['source_feature']);layers.add(r['layer_kind']);status[r['coverage_status']]+=1
            percell[r['barcode']].add('AVAILABLE' if r['coverage_status'] in ('OBSERVED_ZERO','EXISTING_VALUE_AVAILABLE') else r['coverage_status'])
    check('ADT_exact_key_closure',len(seen)==620274 and not duplicate and len(proteins)==19 and len(layers)==2 and set(percell)==set(keys),dict(keys=len(seen),proteins=len(proteins),layers=len(layers),duplicates=duplicate))
    check('ADT_per_cell_status_coherent',all(len(s)==1 for s in percell.values()),'Availability shared over 19 x 2; zero remains separately recorded')
    cellstatus=collections.Counter(next(iter(x)) for x in percell.values())
    expected={'AVAILABLE':7149,'NOT_EVALUATED_IN_PRIOR_QUERY':5058,'NOT_MAPPED_IN_AUTHORIZED_SOURCE':1586,'NO_AUTHORIZED_SOURCE_ROUTE':2530}
    check('ADT_cell_counts',dict(cellstatus)==expected,dict(cellstatus))
    cross=rows(T/'legacy_membership_crosswalk.csv');isolation=rows(RUN/'isolation/legacy_membership_preservation_only.csv')
    check('legacy_membership_exact_preservation',{r['barcode']:r['legacy_membership'] for r in cross}=={r['barcode']:r['legacy_membership'] for r in isolation} and len(cross)==16323,'All 16323 classifications unchanged')
    member=collections.Counter(r['legacy_membership'] for r in cross);check('legacy_127_473',member=={'candidate127':127,'supporting473':473,'neither':15723},dict(member))
    seal=json.loads((RUN/'logs/M2_interpretation_proposal_seal.json').read_text(encoding='utf-8'));cx=json.loads((RUN/'logs/legacy_crosswalk_receipt.json').read_text(encoding='utf-8'))
    check('proposal_sealed_before_crosswalk',seal['time_utc']<cx['membership_values_opened_utc'] and sha(T/'cluster_interpretation_proposed.csv')==seal['proposal']['sha256'],'Hash preserved; no post-crosswalk proposal edit')
    for file,n in [('synthetic_rule_tests.csv',12),('activation_hits_boundary_tests.csv',4)]:
        r=rows(T/'M3_revision01'/file);check('M3_'+file,len(r)==n and all(x['passed']=='True' for x in r),n)
    r=rows(T/'M3_revision01/actual_impact_comparison.csv');check('M3_activated_hit_fix_delta_zero',len(r)==16323 and all(x['any_result_changed']=='False' for x in r),16323)
    r=rows(T/'M3_revision01/legacy_reproduction_QC.csv');check('M3_legacy_reproduction',len(r)==16323 and all(all(x[k]=='True' for k in ['legacy_class_equal','legacy_multi_equal','legacy_high_equal']) for x in r),16323)
    r=rows(T/'M3_revision01/rule_reachability_shadow.csv');shadow={k:sum(x[k]=='True' for x in r) for k in ['rule_reachability_shadow','strict_context_shadow','changed']}
    check('M3_shadow_diagnostic_counts',shadow==dict(rule_reachability_shadow=132,strict_context_shadow=2,changed=5),shadow)
    ledger=rows(T/'canonical_feature_test_ledger.csv');check('93x11_feature_ledger',len(ledger)==1023 and len({(r['gene'],r['cluster']) for r in ledger})==1023 and all(r['current_feature_presence']=='NOT_EVALUABLE' for r in ledger),'No raw absence inferred')
    pairs=rows(T/'same_cell_pair_descriptions.csv');check('8x11_pairs_NA',len(pairs)==88 and all(r['n_pair_measured']=='NA' and r['n_both_detected']=='NA' and r['status']=='NOT_EVALUABLE' for r in pairs),'Not evaluated is not zero')
    for name in ['canonical_cluster_summary.csv','canonical_unit_cluster_summary.csv']:
        r=rows(T/name);check(name+'_honest_NA',all(x['n_measured']=='NA' and x['mean']=='NA' and x['status']=='NOT_EVALUABLE' for x in r),len(r))
    check('historical_positive_only_3307',len(rows(T/'historical_positive_HVG_markers.csv'))==3307,'Original p-values copied as historical, no new tests')
    prop=rows(T/'cluster_interpretation_proposed.csv');dep=rows(T/'definition_and_independence_ledger.csv')
    check('proposal_11x5_and_four_sources',len(prop)==55 and len(dep)==220 and {x['cluster'] for x in prop}==set(counts),'Explicit limitations for every cluster')
    readmanifest=json.loads((RUN/'canonical/canonical_readout_manifest.json').read_text(encoding='utf-8'))
    for x in readmanifest['files']:
        p=RUN/'canonical/collected'/x['name'];check('remote_collected_'+x['name'],p.stat().st_size==x['bytes'] and sha(p)==x['sha256'],'Collected original file intact')
    before=json.loads((RUN/'logs/closeout_inputs_pre.json').read_text(encoding='utf-8'))['inputs'];post=[]
    for x in before:
        p=ROOT/x['path'];digest=sha(p);b=p.stat().st_size
        post.append(dict(path=x['path'],pre_bytes=x['bytes'],post_bytes=b,pre_sha256=x['sha256'],post_sha256=digest,unchanged=digest==x['sha256'] and b==x['bytes']))
    check('all_prior_inputs_and_checkpoints_preserved',all(x['unchanged'] for x in post),len(post))
    out('input_hashes_pre_post',post)
    out('delivery_QA',checks)
    js(RUN/'logs/delivery_QA01_receipt.json',dict(pid=os.getpid(),start=start,end=now(),checks=len(checks),passed=sum(x['passed'] for x in checks),status='TECHNICAL_DELIVERY_QA_ONLY',new_RDS_reads=0,new_SSH=0))
    js(RUN/'logs/delivery_facts.json',dict(n_cells=len(a),clusters=counts,unknown_units=unknown,ADT_row_status_counts=status,ADT_cell_counts=cellstatus,legacy_membership_counts=member,shadow=shadow,input_pre_post_count=len(post),proposal_sha256=seal['proposal']['sha256'],proposal_seal_time=seal['time_utc']))
    assert all(x['passed'] for x in checks),[x for x in checks if not x['passed']]
    print(f'Delivery QA {len(checks)}/{len(checks)} passed; scientific status remains PARTIAL.')
if __name__=='__main__':main()
