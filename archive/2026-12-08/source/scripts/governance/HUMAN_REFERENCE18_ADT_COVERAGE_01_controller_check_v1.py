"""Independent acceptance of CSV/JSON evidence; no expression analysis or RDS."""
from pathlib import Path
import csv, json, hashlib, collections, datetime
R=Path(__file__).resolve().parents[2]
P=R/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
O=P.parent/'controller_review_v1'
S=R/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f: yield from csv.DictReader(f)
def js(p): return json.loads(p.read_text(encoding='utf-8-sig'))
def sha(p):
    with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()
checks=[]
def ck(k,v):
    checks.append({'check':k,'pass':bool(v)})
    if not v:
        (O/'controller_checks_failed.json').write_text(json.dumps(checks,indent=2),encoding='utf-8')
        raise AssertionError(k)
task=R/'reports/tasks/HUMAN-REFERENCE18-ADT-COVERAGE-01_executor_task_v1.md'
ck('taskbook_exact',sha(task)=='045a2735993bb235c3bbaff55ff65589b7298ff8fbb8f4f51de4b492a6d7b41c' and task.stat().st_size==5981)
manifest=js(P/'output_manifest_v2.json')
files=manifest.get('files',manifest.get('artifacts',[]))
ck('manifest_unique',len(files)>0 and len(files)==len({r['path'] for r in files}))
for r in files:
    p=(P/r['path']).resolve()
    ck('output:'+r['path'],p.is_relative_to(P.resolve()) and p.is_file() and p.stat().st_size==r['bytes'] and sha(p)==r['sha256'])
pre=js(P/'input_pre.json')['inputs'];post=js(P/'input_post.json')['inputs']
ck('input_paths_unique',len(pre)==37 and len({r['path'] for r in pre})==37 and {r['path'] for r in pre}=={r['path'] for r in post})
pd={r['path']:r for r in post}
for a in pre:
    p=Path(a['path']);b=pd[a['path']]
    ck('input:'+str(p.name),a['bytes']==b['bytes']==p.stat().st_size and a['sha256']==b['sha256']==sha(p))
pred={r['barcode']:r for r in rows(R/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')}
ck('frozen_16323_11_127_473',len(pred)==16323 and len({r['cluster'] for r in pred.values()})==11 and collections.Counter(r['legacy_membership'] for r in pred.values())['candidate127']==127 and collections.Counter(r['legacy_membership'] for r in pred.values())['supporting473']==473)
target={b:r for b,r in pred.items() if r['author_label']=='CD8.TPEX'}
t=list(rows(P/'cell_coverage_trace.csv'));td={r['barcode']:r for r in t}
ck('18_exact_neither',len(t)==18 and set(td)==set(target) and all(r['legacy_membership']=='neither' for r in target.values()))
ck('trace_identity_exact',all(all(td[b][a]==r[z] for a,z in [('author_label','author_label'),('cluster','cluster'),('query_working_unit','working_unit_id'),('legacy_membership','legacy_membership')]) for b,r in target.items()))
source={r['source_barcode']:r for r in rows(S/'source_cell_inventory.csv')}
for r in t:
    if r['dataset']=='GSE314596':
        key=r['barcode'].removeprefix('atlas_GSE314596_');hit=source.get(key)
        ck('exact_inventory:'+r['cell_label'],(r['exact_source_inventory_hit']=='True')==(hit is not None))
        if hit: ck('source_unit:'+r['cell_label'],hit['source_unit']==r['source_unit']==r['query_working_unit'])
full=[r['source_feature'] for r in rows(S/'source_ADT_feature_names.csv')]
delivered=list(rows(P/'full_source_panel_inventory.csv'))
ck('full279_order_and_19_scope',full==[r['source_feature'] for r in delivered] and len(full)==279 and sum(r['selected_for_prior_value_export']=='True' for r in delivered)==19)
public=list(rows(O/'GSE314596_TotalSeqA_Amgen.feature_ref.csv'))
ck('public279_TCF_TOX_not_listed',len(public)==279 and all(r['feature_type']=='Antibody Capture' for r in public) and not any(s in r[k].upper() for r in public for k in ['id','name'] for s in ['TCF1','TCF7','TOX']))
vals=list(rows(P/'existing_8cell_values_audit.csv'));vk={(r['barcode'],r['source_feature'],r['layer_kind']):r for r in vals}
ck('304_unique_8x19x2',len(vals)==len(vk)==304 and len({r['barcode'] for r in vals})==8 and len({(r['barcode'],r['source_feature']) for r in vals})==152)
observed={};background=collections.defaultdict(set)
units={r['source_unit'] for r in vals}
for kind in ['counts','data']:
    for r in rows(S/f'protein_{kind}_long.csv'):
        key=(r['barcode'],r['source_feature'],r['layer_kind'])
        if r['availability_status'] in ['OBSERVED_ZERO','OBSERVED_NONZERO']:
            if r['source_unit'] in units: background[r['barcode']].add((r['source_feature'],r['layer_kind']))
            if r['barcode'] in target: observed[key]=r
ck('304_all_original_fields_exact',set(observed)==set(vk) and all(all(vk[k][f]==v for f,v in row.items()) for k,row in observed.items()))
ref=list(rows(P/'reference_barcode_index.csv'));refd={r['barcode']:r for r in ref}
expected={b for b,k in background.items() if len(k)==38 and b not in target}
ck('reference_universe_from_original_values',len(ref)==1982 and len(refd)==1982 and set(refd)==expected)
ck('reference_roles_exact',all(r['legacy_membership']==pred[b]['legacy_membership'] and r['frozen_cluster']==pred[b]['cluster'] and r['source_unit']==pred[b]['working_unit_id'] for b,r in refd.items()))
roles=collections.Counter(r['legacy_membership'] for r in ref)
ck('reference_30_candidate_0_supporting',roles['candidate127']==30 and roles['supporting473']==0 and roles['neither']==1952)
avail=list(rows(P/'reference_availability_by_unit_state.csv'))
for r in avail:
    pool=[x for x in ref if x['source_unit']==r['source_unit']];basis=r['basis']
    if basis=='ALL_EXISTING_MEASURED_BACKGROUND': selected=pool
    elif basis=='NEITHER_BACKGROUND': selected=[x for x in pool if x['legacy_membership']=='neither']
    elif basis.startswith('OLD_CANDIDATE_SPECIFIC_'): selected=[x for x in pool if x['old_'+basis[-1]+'_eligible']=='True']
    elif basis.startswith('FROZEN_CLUSTER_'): selected=[x for x in pool if x['frozen_cluster']==basis.removeprefix('FROZEN_CLUSTER_')]
    else: continue
    ck('reference_count:'+r['cell_label']+':'+basis,len(selected)==int(r['available_reference_n']) and sum(x['legacy_membership']=='candidate127' for x in selected)==int(r['candidate127_overlap_n']))
eight=sorted({r['cell_label']:td[r['barcode']] for r in vals}.values(),key=lambda x:x['cell_label'])
case=[]
for r in eight:
    bg=[x for x in ref if x['source_unit']==r['source_unit'] and x['legacy_membership']=='neither']
    case.append({'cell_label':r['cell_label'],'source_unit':r['source_unit'],'cluster':r['cluster'],'neither_background_n':len(bg),'same_cluster_neither_n':sum(x['frozen_cluster']==r['cluster'] for x in bg),**{k+'_eligible_n':sum(x['old_'+k+'_eligible']=='True' for x in bg) for k in ['N','M','A']}})
qc=list(rows(P/'QC.csv'));ck('executor_qc_true',len(qc)==35 and all(r['passed']=='True' for r in qc))
log=js(P/'execution_log.json');ck('no_expression_or_effects',all(log['summary'][k]==0 for k in ['RDS_reads','SSH_calls','new_protein_extraction','new_effects_or_scores_or_ranks']))
result={'time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'all_pass':True,'checks':checks,'manifest_n':len(files),'input_n':len(pre),'executor_qc_n':len(qc),'eight_case_reference_counts':case,'public_name_routes':dict(collections.Counter(r['relation_status'] for r in rows(P/'public_panel_source_name_audit.csv'))),'status_before_controller_update_sha256':sha(R/'STATUS.md'),'limitation':'Audit of existing records; no new biological effect computed; referenced source RDS not rehashed/read this turn'}
(O/'controller_checks_v1.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps({k:v for k,v in result.items() if k!='checks'},ensure_ascii=False,indent=2))
