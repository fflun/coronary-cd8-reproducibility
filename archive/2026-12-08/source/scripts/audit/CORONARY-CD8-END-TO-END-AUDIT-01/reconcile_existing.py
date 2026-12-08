"""Read existing CSV exports only; never load RDS or invoke an analysis entrypoint."""
import csv, json, hashlib, math
from collections import Counter, defaultdict
from pathlib import Path
ROOT=Path(__file__).resolve().parents[3]
OUT=ROOT/'reports/audits/CORONARY-CD8-END-TO-END-AUDIT-01'
OUT.mkdir(parents=True,exist_ok=True)
def read(p):
    with (ROOT/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def yes(x):return str(x).lower() in ('true','1')
def index(rs,k):
    d={r[k]:r for r in rs};assert len(d)==len(rs);return d
pred=index(read('results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv'),'barcode')
cw=index(read('results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/cell_key_crosswalk.csv'),'cell_key')
old=index(read('results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv'),'barcode')
six=read('results/HUMAN_REFERENCE6_DESCRIBE_01_v1/run01/cell_evidence.csv')
can={k for k,r in old.items() if yes(r['in_candidate127'])}
sup={k for k,r in old.items() if yes(r['in_supporting473'])}
ref={k for k,r in pred.items() if r['author_label']=='CD8.TPEX'}
s6={r['barcode'] for r in six}
checks=[]
def ck(n,v):checks.append(dict(check=n,passed=bool(v)));assert v,n
ck('three_16323_universes_equal',set(pred)==set(cw)==set(old) and len(pred)==16323)
ck('old_disjoint_127_473',len(can)==127 and len(sup)==473 and not can&sup)
ck('reference_18_parallel_not_subset',len(ref)==18 and not ref&(can|sup))
ck('six_subset_of_reference18_neither',len(s6)==6 and s6<=ref and not s6&(can|sup))
ck('crosswalk_labels_and_membership',all(cw[k]['reference_label']==pred[k]['author_label'] and yes(cw[k]['candidate127'])==(k in can) and yes(cw[k]['supporting473'])==(k in sup) for k in cw))
ck('support_margin',all(math.isclose(float(r['top1_support'])-float(r['top2_support']),float(r['margin']),abs_tol=1e-12) for r in pred.values()))
cluster=defaultdict(list)
for r in cw.values():cluster[r['cluster']].append(r)
overview=read('results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/all_cluster_state_overview.csv')
agg=[]
for r in overview:
    rr=cluster[r['cluster']];co=Counter(x['cohort'] for x in rr);ss=Counter(x['sample_key'] for x in rr)
    ck('cluster_'+r['cluster']+'_counts',len(rr)==int(r['n_CD8']) and dict(co)==json.loads(r['cohort_counts_json']) and dict(ss)==json.loads(r['sample_counts_json']))
    ck('cluster_'+r['cluster']+'_dominance',math.isclose(max(co.values())/len(rr),float(r['largest_cohort_fraction'])) and math.isclose(max(ss.values())/len(rr),float(r['largest_sample_fraction'])))
    agg.append(dict(cluster=r['cluster'],n=len(rr),largest_cohort=r['largest_cohort'],cohort_fraction=max(co.values())/len(rr),largest_sample_fraction=max(ss.values())/len(rr),state=r['original_state_overlay'],annotation=r['original_working_annotation']))
side=read('results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/score_sidecar.csv')
result=dict(scope='Existing exports, no expression recalculation; full end-to-end rerun NOT VERIFIED',
 independent_checks=checks,CD8=len(pred),old_candidate=len(can),old_supporting=len(sup),reference_TPEX=len(ref),patient_linked_subset=len(s6),
 intersections={'candidate_supporting':len(can&sup),'candidate_reference_TPEX':len(can&ref),'supporting_reference_TPEX':len(sup&ref),'six_reference':len(s6&ref)},
 labels=dict(Counter(r['author_label'] for r in pred.values())),
 CD8_by_dataset=dict(Counter(r['dataset'] for r in pred.values())),
 TPEX_by_dataset=dict(Counter(pred[k]['dataset'] for k in ref)),six_by_dataset=dict(Counter(pred[k]['dataset'] for k in s6)),
 cluster_overview=agg,scrublet_sidecar_rows=len(side),scrublet_sidecar_schema=list(side[0]),
 privacy='Aggregate-only receipt; no clinical identifiers, barcode list, server credentials or source expression included')
with (OUT/'reconciliation.json').open('x',encoding='utf-8') as f:json.dump(result,f,ensure_ascii=False,indent=2)
print(json.dumps({k:v for k,v in result.items() if k not in ('cluster_overview','independent_checks')},ensure_ascii=False,indent=2))
