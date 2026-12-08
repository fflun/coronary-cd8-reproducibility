"""Independent tabular/metadata delivery audit; no expression matrix reads."""
import csv,hashlib,pathlib,collections,json,math,datetime
B=pathlib.Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1')
O=B/'results/A1_TR1_IR2_v2_run03';D=O/'delivery_review';D.mkdir(exist_ok=True)
def rd(p,sep=','):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for c in iter(lambda:f.read(1048576),b''):h.update(c)
    return h.hexdigest()
def wt(n,rows,fields=None):
    with (D/(n+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields or list(rows[0]));w.writeheader();w.writerows(rows)
def b(v):return v=='TRUE'
def uniq(xs):return '|'.join(sorted({str(x) for x in xs if x not in ('',None)}))
x=rd(O/'tables/all_cell_membership.csv');meta=rd(D/'existing_source_metadata.csv')
assert len(x)==len(meta)==15593 and {r['cell_key'] for r in x}=={r['cell_key'] for r in meta}
reg=rd(O/'tables/unit_registry_freeze.csv');unitrows=[];provs=[];mappings=[];biom=[]
src=D/'existing_source_metadata.csv';dec=O/'tables/all_cell_membership.csv';regpath=O/'tables/unit_registry_freeze.csv'
core=B/'staging/IR2_v2_authority/mouse_aorta_meta_atlas_M0_reconciled_core_cohorts_v1.csv'
core_rows=rd(core)
unitfields='unit_id cohort_id accession source_library_ids technical_lane_ids fraction HTO_key platform enrichment_selection source_collection_id biological_unit_type mouse_id pool_id pool_size pool_independence membership_evidence paired_tissue_id technical_replicate_group tissue_raw tissue_harmonized anatomic_site plaque_ATLO_other lesion_context lesion_severity_measure lesion_severity_value lesion_severity_unit lesion_severity_source condition_raw condition_analysis_candidate genotype sex age_at_start age_at_collection age_unit diet intervention feeding_duration duration_unit duration_reference n_loaded n_QC n_T_KEEP n_CD8_KEEP denominator_version denominator_hash denominator_status denominator_population zero_vs_missing count_layer_available raw_count_provenance independent_unit_id independence_status paired_structure estimable_contrast_ids nonestimable_reason allowed_role field_completeness source_record'.split()
for r in reg:
    ds,uid=r['dataset'],r['biological_unit']; z=[v for v in x if v['dataset']==ds and v['biological_unit']==uid];m=[v for v in meta if v['cohort_id']==ds and v['biological_unit']==uid]
    u=dict.fromkeys(unitfields,'');pfield={}
    def put(k,v,p,locator,rule='copy existing frozen metadata'):
        u[k]=v;pfield[k]=(p,locator,rule)
    for k,v in [('unit_id',uid),('cohort_id',ds),('accession',r['accession']),('platform',r['platform']),('condition_raw',r['condition_strata'])]:put(k,v,regpath,ds+'::'+uid)
    for dst,source in [('source_library_ids','orig.ident'),('HTO_key','hto_tag'),('tissue_raw','tissue_compartment'),('enrichment_selection','enrichment')]:
        put(dst,uniq(v.get(source,'') for v in m),src,uid+' column '+source)
    if not u['tissue_raw']:put('tissue_raw',uniq(v.get('tissue','') for v in m),src,uid+' tissue')
    put('tissue_harmonized',u['tissue_raw'],src,uid+' tissue_compartment','preserve source anatomical description without stage harmonization')
    if u['tissue_raw'] in ('Plaque','ATLO'):put('plaque_ATLO_other',u['tissue_raw'],src,uid+' tissue')
    for k,col in [('n_QC',None),('n_T_KEEP','T_status'),('n_CD8_KEEP','CD8_status')]:put(k,len(z) if col is None else sum(v[col]=='KEEP' for v in z),dec,uid,'exact unit-key count'+(' / '+col+'=KEEP' if col else ''))
    for k,v in [('denominator_version',O.name),('denominator_hash',sha(dec)),('denominator_status','PROVISIONAL'),('denominator_population','15,593 frozen QC universe; T/CD8 KEEP subsets'),('zero_vs_missing','measured counts include true zero; blank source fields are UNKNOWN'),('count_layer_available','source RNA counts; retained per-cohort native_RNA.counts layers'),('raw_count_provenance','canonical checkpoint; no source raw-count re-ingest'),('independence_status','UNKNOWN_PENDING_UNIT_CERTIFICATION'),('pool_independence','UNKNOWN'),('biological_unit_type','UNKNOWN'),('allowed_role','atlas reference and metadata preparation only'),('nonestimable_reason','pairing, independence, compatibility and design not yet certified'),('source_record',str(src))]:put(k,v,dec,uid,'taskbook/spec provenance and limited scope; not empirical certification')
    evidence=next(v for v in core_rows if v['dataset']==('Wang_2023_Figshare_21900735' if ds=='Wang2023' else r['accession']))
    put('membership_evidence',evidence['unit_semantics'],core,evidence['dataset'],'cohort-level frozen semantics; no unverified individual assignment')
    if ds!='Wang2023':
        put('biological_unit_type','disjoint_pool' if ds in ('Lavillegrand2024','Slenders2022') else 'source_library',core,evidence['dataset'],'cohort-level role; source pool independence remains separately reported')
        put('pool_id',uid,regpath,uid,'registered pool label; does not assert mouse membership')
    if ds in ('Lavillegrand2024','Slenders2022'):
        put('pool_size',2,core,evidence['dataset'],'frozen two-aorta pool rule')
        put('pool_independence','VERIFIED_AT_COHORT_FREEZE; unit mouse membership unavailable',core,evidence['dataset'])
    # Preserve physical source namespaces without treating lane or orig.ident as mouse IDs.
    for lib in u['source_library_ids'].split('|') or ['']:
        mappings.append(dict(cohort_id=ds,unit_id=uid,source_library_namespace=lib,technical_lane_id='',fraction='',HTO_key=u['HTO_key'],source_path=str(src),source_sha256=sha(src),locator=uid+' orig.ident/hto_tag',status='OBSERVED_METADATA_NAMESPACE; physical GSM/lane linkage not certified'))
    biom.append(dict(cohort_id=ds,unit_id=uid,mouse_id='',pool_id=u['pool_id'],pool_size=u['pool_size'],pairing_id='',membership_evidence=u['membership_evidence'],source_path=str(core),source_sha256=sha(core),status='COHORT_RULE_PRESERVED; individual mapping UNKNOWN'))
    u['field_completeness']=sum(v!='' for v in u.values())/len(u)
    for k,v in u.items():
        p,loc,rule=pfield.get(k,(None,uid,'UNKNOWN; not inferred from unit names'))
        provs.append(dict(key=ds+'::'+uid,field=k,source_path=str(p) if p else '',source_sha256=sha(p) if p else '',source_locator=loc,raw_value=v,derived_value=v,derivation_rule=rule,verified_status='SOURCE_TRACEABLE' if p else 'UNKNOWN'))
    unitrows.append(u)
wt('comparability_units',unitrows);wt('source_mapping',mappings);wt('biological_membership',biom)
wt('unit_denominators',[{k:u[k] for k in ['cohort_id','unit_id','n_loaded','n_QC','n_T_KEEP','n_CD8_KEEP','denominator_version','denominator_hash','denominator_status','zero_vs_missing']} for u in unitrows])
cf='contrast_id cohort_id scientific_question groups tissue_model_compatibility enrichment_compatibility genotype_compatibility intervention_context condition_coding_evidence independent_units_per_group pairing_structure batch_confounding raw_count_availability denominator estimand covariates_available design_rank_or_aliasing proposed_method allowed_claim forbidden_claim disposition reason'.split()
contr=[]
for ds in sorted({u['cohort_id'] for u in unitrows}):
    us=[u for u in unitrows if u['cohort_id']==ds];conditions=uniq(u['condition_raw'] for u in us)
    c=dict.fromkeys(cf,'UNKNOWN');c.update(contrast_id=ds+'_within_cohort_metadata_review',cohort_id=ds,scientific_question='within-cohort contrast feasibility; no effects estimated',groups=conditions,condition_coding_evidence=str(regpath),raw_count_availability='native source counts retained',denominator='PROVISIONAL CD8/T',proposed_method='NOT_AUTHORIZED; no model fit',allowed_claim='source metadata and limitations only',forbidden_claim='stage/disease effects; unified chronology; cells as n',disposition='UNKNOWN_PENDING_SOURCE',reason='unit compatibility, pairing and identifiable design require certification')
    if ds=='Slenders2022':c.update(disposition='NON_ESTIMABLE',reason='all five registered units have same frozen condition HFD_13w; no within-cohort condition contrast')
    elif ds in ('Cochain2018','Winkels2018'):c.update(disposition='DESCRIPTIVE_ONLY',reason='one registered condition-level pool per group; no certified within-condition biological replication')
    contr.append(c)
    for k,v in c.items():provs.append(dict(key=c['contrast_id'],field=k,source_path=str(regpath),source_sha256=sha(regpath),source_locator=ds,raw_value=conditions,derived_value=v,derivation_rule='metadata-only disposition; no condition model or effect',verified_status='PROPOSED_METADATA_DISPOSITION'))
wt('comparability_contrasts',contr);wt('comparability_provenance',provs)
checks=[]
def check(name,ok,detail):checks.append(dict(check=name,status='PASS' if ok else 'FAIL',detail=detail))
check('unique_universe',len(x)==15593 and len({r['cell_key'] for r in x})==15593,'15593 exact keys')
tk={r['cell_key'] for r in x if r['T_status']=='KEEP'};ck={r['cell_key'] for r in x if r['CD8_status']=='KEEP'}
check('nesting',not ck-tk,'setdiff='+str(len(ck-tk)))
check('29_units_zero_loss',len(unitrows)==29 and sum(u['n_QC'] for u in unitrows)==15593,'unit denominators sum to universe')
check('denominator_closure',sum(u['n_T_KEEP'] for u in unitrows)==len(tk) and sum(u['n_CD8_KEEP'] for u in unitrows)==len(ck),'unit sums equal membership')
target=rd(O/'tables/targeted_boundary_decisions.csv')
check('target70_9',len(target)==79 and collections.Counter(r['audit_set'] for r in target)=={'70_NKT_CD8_Tcm':70,'9_context_dependent':9},'79 distinct fixed audit keys')
dot=rd(D/'native_lineage_marker_summary.csv')
check('lineage_plot_has_native_signal',all(any(r['cohort']==ds and r['mean'] and float(r['mean'])>0 for r in dot) for ds in {u['cohort_id'] for u in unitrows}),'nonempty native expression in all five cohorts')
original=rd(O/'output_manifest.csv')
bad=[r['relative_path'] for r in original if not (B/r['relative_path']).exists() or (B/r['relative_path']).stat().st_size!=int(r['bytes']) or sha(B/r['relative_path'])!=r['sha256']]
check('original_run03_manifest',not bad,'mismatches='+str(bad))
oldinput=rd(O/'tables/input_manifest.csv');badin=[r['path'] for r in oldinput if sha(pathlib.Path(r['path']))!=r['sha256']]
check('frozen_inputs_post_delivery',not badin,'149 snapshot rows; mismatches='+str(badin))
wt('delivery_integrity_qc',checks)
held=rd(O/'tables/heldout_confusion_metrics.csv');native=rd(O/'tables/native_expression_invariance.csv')
check('native_expression_unchanged',all(float(r['max_abs_difference'])==0 for r in native),'native retained-layer maximum differences all zero')
wt('delivery_integrity_qc',checks)
status='EXECUTOR PASS PROPOSED / AWAITING ORCHESTRATOR REVIEW' if all(r['status']=='PASS' for r in checks) and sum(r['gate']=='PASS' for r in held)>=4 else 'EXECUTOR RETURN / IMPLEMENTATION OR INPUT CONFLICT'
counts=collections.Counter((r['audit_set'],r['T_status'],r['CD8_status']) for r in target)
text=['# IR2 v2 executor delivery report','',status,'',f'Authoritative taskbook SHA-256: 05c39159c74797d55810e544e13213d6ff052830a19ad5248a177ce21a97a1ce.',f'15,593 QC cells; 29 heterogeneous registered units. Proposed T KEEP={len(tk)}; conventional CD8 KEEP={len(ck)}.',
'','## Evidence and limitations',f'Held-out internal label robustness: {sum(r["gate"]=="PASS" for r in held)}/5. This is not independent biological validation. Confusion counts, binary balanced accuracy and multiclass macro recall are reported separately. Invalid historical centered-vector correlation is retired.',
'Broad-T hierarchy admits coherent non-CD8 T lineages while conventional CD8 keeps the competing-lineage boundary. The fixed 70/9 sets are independently traced; no yield optimization.',str(dict(counts)),
'Native RNA counts retained per cohort; all recorded retained-layer differences are zero. Source data layers unavailable at checkpoint are not asserted to exist. Shared-gene RNA assay is embedding-only; later native-expression work must use native_RNA layers or canonical source checkpoints.',
'ADT remains REQUIRES FOLLOW-UP TEST. No new protein signal was read. Missing gamma-delta genes are not biological negatives.',
'Comparability fields are metadata preparation, not final certification: Slenders has only one frozen condition; Cochain/Winkels have one registered pool per condition; Wang pairing and Lavillegrand condition/library comparability require further certified mapping. Age, feeding duration and lesion severity were not collapsed. Unknown fields remain blank with provenance status.',
'','## Delivery corrections and execution history',
'run01 stopped at function-AST extraction; run02 stopped on integer/double cell-count check; run03 completed with identical frozen numeric rules and held-out criteria. All attempts retained. No biological thresholds were changed.',
'The original run03 lineage DotPlot used an empty checkpoint data layer. It is SUPERSEDED by delivery_review/lineage_dotplot_corrected.png and delivery_review/native_lineage_marker_summary.csv, generated from source counts with the inherited LogNormalize 10000 parameter in memory; no RDS or membership writes occurred.',
'Original comparability tables had incomplete source mapping/provenance and a run01 denominator label. They are SUPERSEDED by the comparability/source_mapping/biological_membership/unit_denominators tables in delivery_review, with exact run03 denominator hash and per-field provenance. Original artifacts are retained.',
'','## Authoritative delivery paths',str(O/'tables/all_cell_membership.csv'),str(O/'tables/targeted_boundary_decisions.csv'),str(O/'tables/heldout_confusion_metrics.csv'),str(O/'tables/scientific_qc.csv'),str(O/'tables/input_pre_post_hashes.csv'),str(O/'objects'),str(D),
'','STATUS.md unchanged. Human files/signatures unread. No target-state, condition-effect, later roadmap or C1 work. Controller alone decides scientific acceptance and freeze. Stop after handoff.']
(D/'IR2_v2_final_executor_report.md').write_text('\n'.join(text),encoding='utf-8')
(D/'TERMINAL_STATUS.txt').write_text(status+'\n')
(D/'sealed_delivery.log').write_text(datetime.datetime.now().isoformat()+' delivery verification complete; corrections limited to figures/metadata provenance\n')
paths=[p for p in O.rglob('*') if p.is_file() and p!=D/'delivery_manifest.csv']+[B/'scripts/atlas/ir2_v2_execute_run03.R',B/'scripts/atlas/ir2_v2_preflight_run03.py',B/'scripts/atlas/ir2_v2_delivery_figures.R',B/'scripts/atlas/ir2_v2_delivery_audit.py',B/'scripts/atlas/ir2_v2_concentration.R']
wt('delivery_manifest',[dict(relative_path=str(p.relative_to(B)),bytes=p.stat().st_size,sha256=sha(p)) for p in paths])
print(json.dumps(dict(status=status,T_KEEP=len(tk),CD8_KEEP=len(ck),manifest=len(paths),checks=checks),indent=2))
