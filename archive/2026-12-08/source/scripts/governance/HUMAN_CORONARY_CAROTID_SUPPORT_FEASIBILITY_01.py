"""Read-only metadata/key/feature-availability audit. No expression or effect calculation."""
from pathlib import Path
import csv, json, hashlib
from collections import Counter, defaultdict
ROOT=Path(__file__).resolve().parents[2]
T=ROOT/'results/tables'; OUT=ROOT/'results/HUMAN_CORONARY_CAROTID_SUPPORT_FEASIBILITY_01_v1b'
OUT.mkdir(exist_ok=True)
inputs={}
def read(name):
 p=T/name; inputs[str(p.relative_to(ROOT))]=hashlib.sha256(p.read_bytes()).hexdigest()
 with p.open(encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))
def save(name, rows):
 p=OUT/(name+'.csv')
 assert not p.exists(),p
 with p.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def yes(x): return x=='TRUE'
meta=read('atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv')
donors=read('atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv')
part=read('atlas_CD8_only_reviewed_partition_v1.csv')
mem=read('atlas_CD8_B1_function01_candidate_reference_membership.csv')
ge=read('atlas_CD8_B1_function01_gene_effect_summary.csv')
pb=read('atlas_CD8_B1_function01_pseudobulk_DE.csv')
elig=read('atlas_CD8_B1_function01_pseudobulk_eligibility.csv')
program=read('atlas_CD8_B1_function01_program_definitions.csv')
fixed=read('HUMAN-GSE246315-PATIENT-PAIRED-REPLICATION-01_fixed19_evidence_summary_v1a.csv')
original=read('HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv')
mi={r['barcode']:r for r in meta};pi={r['barcode']:r for r in part}
assert len(mi)==len(meta)==16323 and set(mi)==set(pi)
assert sum(yes(r['in_candidate127']) for r in meta)==127
assert sum(yes(r['in_supporting473']) for r in meta)==473
primary=[r for r in mem if r['population_role']=='candidate_primary_126']
refs=[r for r in mem if r['population_role']=='primary_reference' and r['reference_ratio']=='primary_1to5']
if not refs:
 roles=Counter(r['population_role'] for r in mem)
 raise ValueError(f'Inspect exact reference role: {roles}')
assert len(primary)==126 and len(refs)==630
assert len(set(r['barcode'] for r in refs))==630
pm={r['barcode']:r for r in primary}
for r in refs:
 c=pm[r['pairing_candidate_barcode']]
 assert all(r[k]==c[k] for k in ['dataset','unit_id','cluster'])
 assert not yes(mi[r['barcode']]['in_candidate127']) and not yes(mi[r['barcode']]['in_supporting473'])
strata=defaultdict(lambda:Counter()); units=defaultdict(lambda:Counter())
for r in primary+refs:
 role='candidate' if r['barcode'] in pm else 'reference'
 strata[(r['dataset'],r['unit_id'],r['cluster'])][role]+=1
 units[(r['dataset'],r['unit_id'])][role]+=1
assert len(strata)==60
save('matched_strata',[dict(dataset=k[0],working_unit=k[1],NN_cluster=k[2],candidates=v['candidate'],references=v['reference'],annotation=next(r['cd8_broad_annotation_reviewed_v1'] for r in part if r['cd8_partition_reviewed_v1']==k[2])) for k,v in sorted(strata.items())])
save('matched_units',[dict(dataset=k[0],working_unit=k[1],candidates=v['candidate'],references=v['reference'],old_pb_cell_threshold_met=v['candidate']>=5 and v['reference']>=25,NN_clusters=';'.join(sorted(s[2] for s in strata if s[:2]==k))) for k,v in sorted(units.items())])
coh=[]
for ds in sorted(set(r['dataset'] for r in meta)):
 m=[r for r in meta if r['dataset']==ds];c=[r for r in primary if r['dataset']==ds];rr=[r for r in refs if r['dataset']==ds]
 named=sum(r['dataset']==ds and r['row_type']=='verified_donor' and int(r['n_cd8'])>0 for r in donors)
 coh.append(dict(dataset=ds,CD8=len(m),candidate127=sum(yes(r['in_candidate127']) for r in m),supporting473=sum(yes(r['in_supporting473']) for r in m),observed_sample_or_pool_units=len(set(r['working_unit_id'] or r['sample_id'] for r in m)),primary_candidates=len(c),primary_refs=len(rr),matched_units=len(set(r['unit_id'] for r in c)),strata=sum(k[0]==ds for k in strata),donor_status=';'.join(sorted(set(r['donor_status'] for r in m))),named_donors_in_current_manifest_with_CD8=named))
save('cohort_readiness',coh)
gm={r['gene']:r for r in ge};bm={r['gene']:r for r in pb}
assert len(gm)==len(ge) and len(bm)==len(pb)
selection={r['marker'] for r in program if yes(r['selection_feature'])}
rulebook=read('atlas_CD8_target01_evidence_rulebook.csv')
negative_programs={'GZMK_transitional','cytotoxic_terminal','NK_like_boundary','cycling','IFN_response','immediate_early_stress','competing_lineage_contamination'}
negative={r['marker'] for r in program if r['program'] in negative_programs}
context={r['marker'] for r in program if r['program']=='activation_HLAII'}
for name in ['scripts/atlas/10_cd8_target01.R','scripts/atlas/17_b1_cd8_function01_matched_reference.R','reports/HUMAN-CD8-GRAPH-SEMANTICS-REVISION-01_controller_adjudication_v1.md','reports/HUMAN-GSE314596-ICM-NICM-STATE-COMPARISON-01_executor_evidence_v1.md','PROJECT_CURRENT.md','STATUS.md']:
 inputs[name]=hashlib.sha256((ROOT/name).read_bytes()).hexdigest()
family=[r for r in original if yes(r['primary_family'])]
assert len(family)==853 and len(fixed)==19
def cover(gene,fid):
 associated=gene in selection or (gene in gm and yes(gm[gene]['selection_feature']))
 route='B1_PREVIOUS_SELECTION_FLAG' if associated else 'TARGET_NEGATIVE_GATE_GENE' if gene in negative else 'PRIOR_CONTEXT_PROGRAM_NOT_NEW_EVIDENCE' if gene in context else 'NO_EXPLICIT_MARKER_OVERLAP_IN_REVIEWED_RULES_NOT_PROOF_OF_INDEPENDENCE'
 return dict(feature_id=fid,gene=gene,in_saved_B1_gene_table=gene in gm,coronary_selection_associated=associated,negative_gate_overlap=gene in negative,prior_HLAII_context=gene in context,current_evidence_route=route,saved_B1_pseudobulk_status=bm.get(gene,{}).get('status','FEATURE_ABSENT'),mapping='exact_symbol_only_no_alias_imputation')
cov=[cover(r['gene'],r['source_feature_id']) for r in fixed]
fcov=[cover(r['submitted_symbol'],r['feature_id']) for r in family]
save('fixed19_availability_and_circularity',cov);save('fixed853_availability_and_circularity',fcov)
longpath=T/'atlas_CD8_B1_function01_stratum_unit_gene_effects.csv'
inputs[str(longpath.relative_to(ROOT))]=hashlib.sha256(longpath.read_bytes()).hexdigest()
longkeys=Counter(); wanted={r['gene'] for r in fixed}
with longpath.open(encoding='utf-8-sig',newline='') as f:
 for r in csv.DictReader(f):
  if r['gene'] in wanted:
   key=(r['dataset'],r['unit_id'],r['cluster'],r['gene'])
   longkeys[key]+=1
   assert (r['dataset'],r['unit_id'],r['cluster']) in strata
assert len(longkeys)==60*19 and all(v==1 for v in longkeys.values())
save('fixed19_saved_stratum_key_coverage',[dict(gene=g,all_dataset_strata=sum(k[3]==g for k in longkeys),GSE314596_strata=sum(k[0]=='GSE314596' and k[3]==g for k in longkeys),duplicate_keys=sum(v-1 for k,v in longkeys.items() if k[3]==g),effects_read_for_biological_interpretation=False) for g in sorted(wanted)])
summary={'CD8':len(meta),'candidate':127,'supporting':473,'primary_candidates':126,'references':630,'strata':60,'reference_role':refs[0]['population_role'],'19_available':sum(r['in_saved_B1_gene_table'] for r in cov),'19_selection_associated':[r['gene'] for r in cov if r['coronary_selection_associated']],'19_pb_status':dict(Counter(r['saved_B1_pseudobulk_status'] for r in cov)),'853_available':sum(r['in_saved_B1_gene_table'] for r in fcov),'853_coronary_selection_associated':sum(r['coronary_selection_associated'] for r in fcov),'853_pb_status':dict(Counter(r['saved_B1_pseudobulk_status'] for r in fcov)),'family_symbol_duplicates':{k:v for k,v in Counter(r['submitted_symbol'] for r in family).items() if v>1},'old_eligible_pseudobulk_units':[r['unit_id'] for r in elig if yes(r['eligible'])],'cohorts':coh,'no_new_expression_or_effect_analysis':True,'status_not_modified':True}
assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==s for p,s in inputs.items())
summary['fixed19_evidence_routes']=dict(Counter(r['current_evidence_route'] for r in cov))
summary['fixed19_additional_negative_gate_genes']=[r['gene'] for r in cov if r['negative_gate_overlap']]
summary['prior_v1_v1a_are_superseded_draft_coverage_checks']=True
(OUT/'source_hashes.json').write_text(json.dumps(inputs,indent=2),encoding='utf8')
(OUT/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf8')
print(json.dumps(summary,ensure_ascii=False,indent=2))
