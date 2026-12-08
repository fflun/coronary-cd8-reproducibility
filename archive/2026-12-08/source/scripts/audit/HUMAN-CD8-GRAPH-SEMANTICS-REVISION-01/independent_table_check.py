"""Independent CSV arithmetic/lineage checks, without importing executor helpers."""
import csv,json,math,hashlib,statistics,gzip
from collections import Counter,defaultdict
from functools import lru_cache
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
PKG=ROOT/'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01'
OUT=ROOT/'reports/audits/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01'
OUT.mkdir(parents=True,exist_ok=True)
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def yes(v):return str(v).lower() in {'true','1'}
def ix(rows,key):
    d={r[key]:r for r in rows};assert len(d)==len(rows);assert all(d);return d
def close(a,b):return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-11)
checks=[]
def ck(name,value,detail=None):
    checks.append({'check':name,'passed':bool(value),'detail':detail})
    if not value:raise AssertionError(name)
cells=read(PKG/'cell_correspondence.csv');c=ix(cells,'barcode');n=len(c)
raw=read(PKG/'remote/recovery01/cell_correspondence.csv')
orig=read(PKG/'remote/science/original_partition.csv')
reviewed=ix(read(ROOT/'results/tables/atlas_CD8_only_reviewed_partition_v1.csv'),'barcode')
base=ix(read(PKG/'remote/recovery01/baseline_cell_comparison.csv'),'barcode')
ck('16323_exact_order_and_original_partition',n==16323 and [x['barcode'] for x in cells]==[x['barcode'] for x in raw]==[x['barcode'] for x in orig] and set(c)==set(reviewed)==set(base))
ck('original_labels_sources_and_baseline_rows',all(r['old_cluster']==reviewed[k]['cd8_partition_reviewed_v1']==base[k]['old_cluster'] and r['baseline_cluster']==base[k]['baseline_cluster'] and r['dataset']==reviewed[k]['dataset'] and r['sample_batch']==reviewed[k]['sample_batch'] for k,r in c.items()))
bc=Counter((r['old_cluster'],r['baseline_cluster']) for r in cells)
ck('baseline_partition_bijection',len(bc)==11 and len({a for a,b in bc})==11 and len({b for a,b in bc})==11)
counts=Counter((r['old_cluster'],r['shadow_cluster']) for r in cells)
old=Counter(r['old_cluster'] for r in cells);new=Counter(r['shadow_cluster'] for r in cells)
cross=read(PKG/'cluster_crosswalk.csv');ck('full_11_by_15_table',len(cross)==165 and len({(x['old_cluster'],x['shadow_cluster']) for x in cross})==165)
ck('all_crosswalk_counts_and_three_denominators',all(int(r['n'])==counts[(r['old_cluster'],r['shadow_cluster'])] and int(r['old_n'])==old[r['old_cluster']] and int(r['shadow_n'])==new[r['shadow_cluster']] and close(r['old_fraction'],int(r['n'])/int(r['old_n'])) and close(r['shadow_fraction'],int(r['n'])/int(r['shadow_n'])) and close(r['jaccard'],int(r['n'])/(int(r['old_n'])+int(r['shadow_n'])-int(r['n']))) for r in cross))
choose=lambda x:x*(x-1)//2
ab=sum(choose(v) for v in counts.values());aa=sum(map(choose,old.values()));bb=sum(map(choose,new.values()));total=choose(n)
# Integer form avoids the executor's floating combination helper.
ari=(2*(ab*total-aa*bb))/((aa+bb)*total-2*aa*bb)
vi=sum(v/n*(math.log(old[o]/v)+math.log(new[s]/v)) for (o,s),v in counts.items())
reported=js(PKG/'partition_metrics.json')
ck('ARI_and_VI_from_independent_pair_and_conditional_entropy_forms',close(ari,reported['ARI']) and close(vi,reported['VI_nats']))
os=sorted(old,key=int);ns=sorted(new,key=int)
@lru_cache(None)
def optimum(i,mask):
    if i==len(os):return 0
    return max(counts[(os[i],s)]+optimum(i+1,mask|(1<<j)) for j,s in enumerate(ns) if not mask&(1<<j))
aligned=optimum(0,0);alignment=reported['display_alignment']
ck('display_alignment_injective_and_maximal',aligned==reported['optimal_one_to_one_aligned_n']==sum(counts[(o,s)] for s,o in alignment.items()) and len(set(alignment.values()))==11)
local=read(PKG/'cluster_local_changes.csv')
for r in local:
    isold=r['grain']=='old_cluster';key=r['cluster'];hits={other:v for (o,s),v in counts.items() if (o if isold else s)==key for other in [s if isold else o]}
    own=(old if isold else new)[key];otherden=(new if isold else old)[r['largest_partner']];mx=max(hits.values())
    ck('local_'+r['grain']+'_'+key,int(r['n'])==own and int(r['partners'])==len(hits) and hits[r['largest_partner']]==mx==int(r['intersection']) and close(r['retention'],mx/own) and close(r['purity'],mx/otherden) and close(r['jaccard'],mx/(own+otherden-mx)))
cx=ix(read(ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/cell_key_crosswalk.csv'),'cell_key')
pred=ix(read(ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/mapping/author_predictions.csv'),'barcode')
six={r['barcode'] for r in read(ROOT/'results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01/cell_evidence.csv')}
sets={'candidate127':{k for k,v in cx.items() if yes(v['candidate127'])},'supporting473':{k for k,v in cx.items() if yes(v['supporting473'])},'reference_TPEX':{k for k,v in pred.items() if v['author_label']=='CD8.TPEX'},'focus6':six}
ck('frozen_sets_count_relationship',list(map(len,sets.values()))==[127,473,18,6] and not sets['candidate127']&sets['supporting473'] and not (sets['candidate127']|sets['supporting473'])&sets['reference_TPEX'] and six<=sets['reference_TPEX'])
ck('current_cell_flags_and_sample_keys_match_originals',all(yes(r[flag])==(k in selected) for flag,selected in sets.items() for k,r in c.items()) and all(c[k]['sample_key']==cx[k]['sample_key'] for k in c))
tracking=read(PKG/'frozen_sets_tracking.csv');ck('tracking_624_rows_not_unique_cells',len(tracking)==624 and len({(r['frozen_set'],r['barcode']) for r in tracking})==624)
ck('tracking_full_keys_and_peer_denominators',all({r['barcode'] for r in tracking if r['frozen_set']==f}==v for f,v in sets.items()) and all(not yes(r['membership_changed']) and r['old_cluster']==c[r['barcode']]['old_cluster'] and r['shadow_cluster']==c[r['barcode']]['shadow_cluster'] and int(r['other_old_peers_retained'])==counts[(r['old_cluster'],r['shadow_cluster'])]-1 and int(r['other_old_peers_total'])==old[r['old_cluster']]-1 and close(r['peer_retention'],(counts[(r['old_cluster'],r['shadow_cluster'])]-1)/(old[r['old_cluster']]-1)) for r in tracking))
source=read(PKG/'source_composition.csv');expectedsource=Counter()
for r in cells:
    for p in ['old_cluster','shadow_cluster']:
        for field in ['dataset','sample_batch','sample_key']:expectedsource[(p,field,r[p],r[field])]+=1
ck('full_source_composition_no_join_loss',len(source)==len(expectedsource) and all(int(r['n'])==expectedsource[(r['partition'],r['source_field'],r['cluster'],r['source'])] and int(r['cluster_N'])==(old if r['partition']=='old_cluster' else new)[r['cluster']] and close(r['fraction'],int(r['n'])/int(r['cluster_N'])) for r in source))
impact=read(PKG/'frozen_match_dependency_impact.csv');pairsumm={};pairsets={}
for version,path,role,ratio in [
 ('B1_TR1_CURRENT','results/tables/atlas_CD8_B1_match_tr1_candidate_reference_membership.csv','TR1_revised_primary_reference','TR1_primary_1to5'),
 ('BIOLOGY_ACTUAL_V1','results/HUMAN_CD8_BIOLOGY_01_v1/run02/inputs/results/tables/atlas_CD8_B1_function01_candidate_reference_membership.csv','primary_reference','primary_1to5')]:
    rr=[r for r in read(ROOT/path) if r['population_role']==role and r['reference_ratio']==ratio]
    kk={(r['pairing_candidate_barcode'],r['barcode']) for r in rr};pairsets[version]=kk
    ck(version+'_exact_126_by_5',len(rr)==len(kk)==630 and len({b for a,b in kk})==630 and len(Counter(a for a,b in kk))==126 and set(Counter(a for a,b in kk).values())=={5})
    produced={(r['candidate_barcode'],r['reference_barcode']):r for r in impact if r['version']==version and r['row_type']=='pair'}
    ck(version+'_pairs_unchanged',set(produced)==kk and len(produced)==630)
    strat=defaultdict(list);units=defaultdict(list)
    for r in rr:
        a,b=r['pairing_candidate_barcode'],r['barcode'];x,y=c[a],c[b];same=x['shadow_cluster']==y['shadow_cluster'];got=produced[(a,b)]
        assert r['cluster']==x['old_cluster']==y['old_cluster'] and r['dataset']==x['dataset']==y['dataset']
        assert got['candidate_shadow']==x['shadow_cluster'] and got['reference_shadow']==y['shadow_cluster'] and int(got['n_pairs'])==1 and int(got['n_same_shadow'])==int(same)
        st=(r['dataset'],r['unit_id'],r['cluster']);strat[st].append(same);units[st[:2]].append(same)
    for grain,groups in [('stratum',strat),('unit',units)]:
        obs=[r for r in impact if r['version']==version and r['row_type']==grain]
        assert len(obs)==len(groups)
        for r in obs:
            key=(r['dataset'],r['unit_id'],r['old_cluster']) if grain=='stratum' else (r['dataset'],r['unit_id']);vals=groups[key]
            assert int(r['n_pairs'])==len(vals) and int(r['n_same_shadow'])==sum(vals) and close(r['fraction_same_shadow'],sum(vals)/len(vals))
    same=sum(sum(v) for v in strat.values());pairsumm[version]={'pairs':len(rr),'same_shadow':same,'separated':len(rr)-same,'strata':len(strat),'strata_with_separation':sum(not all(v) for v in strat.values())}
    ck(version+'_pair_stratum_unit_denominators',True,pairsumm[version])
shared=len(pairsets['B1_TR1_CURRENT']&pairsets['BIOLOGY_ACTUAL_V1']);overlap={'exact_pairs_shared':shared,'TR1_only':630-shared,'BIOLOGY_v1_only':630-shared}
ck('reported_matching_versions',js(PKG/'matching_version_comparison.json')==dict(pairsumm,version_overlap=overlap))
# Re-group only the saved original values: no new program scores.
summary=read(PKG/'existing_evidence_shadow_summary.csv');si={(r['evidence'],r['grain'],r['group'],r['field'],r['layer']):r for r in summary}
ck('18400_summary_keys_unique',len(si)==len(summary)==18400)
scores=ix(read(ROOT/'results/tables/atlas_CD8_state01_cell_program_scores.csv'),'barcode');ck('score_key_universe',set(scores)==set(c))
fields=[k for k in next(iter(scores.values())) if k.startswith('score_')]+['nFeature_RNA','nCount_RNA']
ck('frozen_12_programs_plus_two_QC',len(fields)==14)
def numeric(v):
    try:q=float(v);return q if math.isfinite(q) else None
    except (ValueError,TypeError):return None
def quant(v,q):
    v=sorted(v);z=(len(v)-1)*q;lo=int(z);hi=min(lo+1,len(v)-1);return v[lo]+(v[hi]-v[lo])*(z-lo)
def summarycheck(observed,vals,is_marker=False):
    vv=[x for x in vals if x is not None]
    assert int(observed['n'])==len(vals) and int(observed['n_evaluable'])==len(vv) and int(observed['n_NA'])==len(vals)-len(vv)
    expected={'median':statistics.median(vv),'q25':quant(vv,.25),'q75':quant(vv,.75),'mean':statistics.fmean(vv)} if vv else {x:None for x in ['median','q25','q75','mean']}
    expected['IQR']=expected['q75']-expected['q25'] if vv else None
    for k,v in expected.items():assert (numeric(observed[k]) is None) if v is None else close(observed[k],v),(k,observed[k],v)
    if is_marker:assert (numeric(observed['n_detected']) is None) if not vv else numeric(observed['n_detected'])==sum(v>0 for v in vv)
    else:assert numeric(observed['n_detected']) is None
groups=defaultdict(list)
for key,r in c.items():
    for grain,gr in [('old_cluster',r['old_cluster']),('shadow_cluster',r['shadow_cluster']),('source_shadow',r['dataset']+'||'+r['shadow_cluster'])]:groups[(grain,gr)].append(key)
for (grain,gr),keys in groups.items():
    for f in fields:summarycheck(si[('existing_program_or_QC',grain,gr,f,'original_value')],[numeric(scores[k][f]) for k in keys])
ck('all_saved_program_QC_regrouped_summaries',True,{'groups':len(groups),'fields':len(fields),'rows':len(groups)*len(fields)})
# Bounded marker read: inspect six predefined biological/context markers, not select new markers.
selected={'TCF7','GZMK','PDCD1','TOX','MKI67','ISG15'};values={g:{} for g in selected};panel=set();source_rows=0
path=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/m1_ir1/interface_revision02/staging/remote/I1/bundle/canonical_cell_values.csv.gz'
with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
    for r in csv.DictReader(f):
        source_rows+=1;panel.add(r['gene'])
        if r['gene'] in selected:
            assert r['barcode'] not in values[r['gene']]
            values[r['gene']][r['barcode']]={l:numeric(r[l]) for l in ['counts','data']}
checked_markers=sorted(selected&panel)
ck('predefined_marker_panel_shape',len(panel)==93 and source_rows==16323*93)
for gene in checked_markers:
    assert set(values[gene])==set(c)
    for (grain,gr),keys in groups.items():
        for layer in ['counts','data']:summarycheck(si[('existing_canonical_marker',grain,gr,gene,layer)],[values[gene][k][layer] for k in keys],True)
ck('six_predefined_marker_existing_values_regrouping',True,{'markers':checked_markers,'rows_checked':len(checked_markers)*len(groups)*2,'all_93_markers_recomputed':False})
lock=js(PKG/'remote/recovery01/parameter_lock.json')
start=js(PKG/'remote/recovery01/start.json');finish=js(PKG/'remote/recovery01/exit.json')
ck('parameter_lock_before_baseline_and_same_parameters',start['time'][:19]<=lock['time'][:19]<=finish['time'][:19] and lock['parameters']['historical_explicit']['k']==20 and lock['parameters']['historical_explicit']['resolution']==.6 and lock['parameters']['new_sensitivity']['prune']==1/15)
before=js(PKG/'remote/science/components_pre.json');emb=js(PKG/'remote/embedding/embedding_receipt.json')
ck('authorized_embedding_source_and_component_identity',emb['original_RDS_reads_total']==2 and emb['source_pre']==emb['source_post']=='52cf5371482f82c5d12d9af7dd782252395f3ef00e100611893b40808a134634' and emb['reduction_object_sha256']==before['reduction_cd8_umap_harmony'] and not emb['new_clustering'] and not emb['new_embedding'])
embedding=read(PKG/'remote/embedding/original_umap.csv');ck('embedding_order_and_finite_coordinates',list(c)==[r['barcode'] for r in embedding] and all(numeric(v) is not None for r in embedding for k,v in r.items() if k!='barcode'))
# Close the actual final BIOLOGY receipt, not just the source-code intention.
final_pairs=read(ROOT/'results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables/frozen_matching_trace.csv')
final_keys={(r['pairing_candidate_barcode'],r['barcode']) for r in final_pairs}
ck('BIOLOGY_final_trace_is_exact_staged_v1',len(final_pairs)==len(final_keys)==630 and final_keys==pairsets['BIOLOGY_ACTUAL_V1'] and all(r['population_role']=='primary_reference' and r['reference_ratio']=='primary_1to5' and r['dataset']==c[r['barcode']]['dataset'] and r['cluster']==c[r['barcode']]['old_cluster'] for r in final_pairs))
absent=[r for r in summary if r['field'] in {'CXCL13','TRAV1-2'}]
ck('absent_feature_NA_not_zero',len(absent)==368 and all(int(r['n_evaluable'])==0 and int(r['n_NA'])==int(r['n']) and all(numeric(r[k]) is None for k in ['median','q25','q75','mean','n_detected','IQR']) for r in absent))
impact_counts=Counter(r['status'] for r in read(PKG/'downstream_impact.csv'))
ck('15_claim_status_counts',impact_counts==Counter({'需要局部修订':8,'可原样保留':4,'当前无法判定':3}))
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
critical={
 'reports/tasks/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_executor_task_v1.md':'850630af855df7ee9b909050fc04d72610e7ff4553e52e1eab2a9a38fba0aafe',
 'results/tables/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_embedding_export_exception_v1.json':'3a4c06688187dffb6a7fade7db065895a50490a8f9145a4b691b40965965001d',
 'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01/executor_evidence.md':'e037880c1446a38ec28aaedea143d8d23657299dd86295c33130f3c6a0d294a1',
 'results/HUMAN_CD8_GRAPH_SEMANTICS_REVISION_01_v1/run01/manifest.json':'19a4971940368d9c409c41846b4ad7a0602cfd18954ca9228623102d05f35fd5'}
ck('four_dispatched_frozen_identities',all(sha(ROOT/p)==h for p,h in critical.items()))
pre={r['path']:r for r in js(PKG/'local_input_pre.json')['files']}
post=js(PKG/'input_integrity_post.json')['inputs']
ck('22_start_and_5_additional_input_identities',len(pre)==22 and len(post)==27 and all(sha(ROOT/r['path'])==r['pre_sha256']==r['post_sha256'] and (ROOT/r['path']).stat().st_size==r['bytes'] and (r['path'] not in pre or pre[r['path']]['sha256']==r['pre_sha256']) for r in post))
code=js(PKG/'manifest.json')['scripts']
ck('eight_packaged_script_identities',len(code)==8 and all(sha(ROOT/r['path'])==r['sha256'] and (ROOT/r['path']).stat().st_size==r['bytes'] for r in code))
result={'task':'HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01','checks':checks,'all_passed':all(r['passed'] for r in checks),'ARI':ari,'VI_nats':vi,'optimal_display_overlap':aligned,'old_clusters':dict(old),'shadow_clusters':dict(new),'frozen_set_shadow_counts':{f:dict(Counter(c[k]['shadow_cluster'] for k in ks)) for f,ks in sets.items()},'matching':dict(pairsumm,version_overlap=overlap),'scope':'all saved cell/table/pair keys; all 12 program+2 QC summaries; six selected predefined markers; no new scores or science','formal_RDS_reads':0,'new_clustering':0,'new_matching':0,'SSH_calls':0}
(OUT/'independent_table_recheck.json').write_text(json.dumps(result,ensure_ascii=False,indent=2,sort_keys=True),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k not in ['checks','old_clusters','shadow_clusters']},ensure_ascii=False))
