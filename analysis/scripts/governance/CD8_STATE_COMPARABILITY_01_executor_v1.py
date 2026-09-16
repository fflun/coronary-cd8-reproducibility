"""Existing CSV-only, species-separated descriptive comparability package."""
import os,sys,time,json,hashlib,traceback,platform
os.environ.update(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1')
from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[2];OUT=ROOT/'results/CD8_STATE_COMPARABILITY_01_v1/run01';S=OUT/'shared'
REPORT=ROOT/'reports/CD8-STATE-COMPARABILITY-01_executor_evidence_v1.md'
SOURCES={};QC=[];GAPS=[]
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def use(rel,role='reviewed existing evidence'):
 p=ROOT/rel if not Path(rel).is_absolute() else Path(rel);key=str(p.relative_to(ROOT)).replace('\\','/')
 if key not in SOURCES:SOURCES[key]={'path':key,'bytes':p.stat().st_size,'sha256':sha(p),'role':role,'source_locator':key,'first_read_utc':pd.Timestamp.now(tz='UTC').isoformat()}
 return p
def text(rel):return use(rel).read_text(encoding='utf-8-sig')
def rd(rel,**kw):return pd.read_csv(use(rel),encoding='utf-8-sig',keep_default_na=False,**kw)
def js(rel):return json.loads(text(rel))
def out(x,path):p=OUT/path;p.parent.mkdir(parents=True,exist_ok=True);assert not p.exists();x.to_csv(p,index=False,na_rep='NA',encoding='utf-8-sig')
def dump(x,path):
 p=OUT/path;p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False,default=str)
def log(msg):
 line=pd.Timestamp.now(tz='UTC').isoformat()+' '+msg;print(line,flush=True)
 with (S/'execution.log').open('a',encoding='utf-8') as f:f.write(line+'\n')
def check(name,actual,expected):
 ok=actual==expected;QC.append({'check':name,'actual':str(actual),'expected':str(expected),'status':'PASS' if ok else 'FAIL'});assert ok,(name,actual,expected)
def yes(s):return s.astype(str).str.lower().isin(['true','1'])
def j(x):return json.dumps(x,ensure_ascii=False,default=str)
def valuecounts(s):return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def long_tables(c,s,which,levels):
 clusters=sorted(c.cluster.unique());rows=[]
 for cl in clusters:
  a=c[c.cluster==cl];counts=a.sample_key.value_counts();nc=len(a)
  for u in s.itertuples():
   num=int(counts.get(u.sample_key,0));den=int(u.n_CD8);rows.append({'cluster':cl,'sample_key':u.sample_key,'n':num,'cluster_n':nc,'sample_CD8_n':den,'fraction_of_cluster':num/nc,'fraction_of_sample_CD8':num/den if den else np.nan})
 out(pd.DataFrame(rows),which+'/cluster_by_sample.csv');check(which+' cluster_sample_sum',sum(r['n'] for r in rows),len(c))
 rows=[]
 for cl in clusters:
  a=c[c.cluster==cl]
  for lab in levels:
   num=int((a.reference_label==lab).sum());rows.append({'cluster':cl,'reference_label':lab,'n':num,'cluster_n':len(a),'fraction_of_cluster':num/len(a),'interpretation':'reference-dependent working label, not original annotation'})
 out(pd.DataFrame(rows),which+'/cluster_by_reference_label.csv');check(which+' cluster_reference_sum',sum(r['n'] for r in rows),len(c))
def enrich_samples(c,s,sets,which):
 for name in sets:s['n_'+name]=s.sample_key.map(c.groupby('sample_key')[name].sum()).fillna(0).astype(int);s['proportion_'+name]=np.where(s.n_CD8>0,s['n_'+name]/s.n_CD8,np.nan)
 counts=c.sample_key.value_counts();check(which+' sample_key_unique',s.sample_key.nunique(),len(s));check(which+' source_key_closure',set(c.sample_key)-set(s.sample_key),set())
 for z in s.itertuples():check(which+' sample_count '+z.sample_key,int(counts.get(z.sample_key,0)),int(z.n_CD8))
 s['original_cluster_counts_json']=s.sample_key.map(c.groupby('sample_key').cluster.apply(valuecounts)).map(lambda v:j(v if isinstance(v,dict) else {}))
 s['reference_label_counts_json']=s.sample_key.map(c.groupby('sample_key').reference_label.apply(valuecounts)).map(lambda v:j(v if isinstance(v,dict) else {}))
 s['cluster_reference_availability']=np.where(s.n_CD8>0,'AVAILABLE_FROZEN_LABELS','OBSERVED_ZERO_CD8; proportions NA')
 s['denominator_rule']='state cell n / sample frozen CD8; zero CD8 -> NA; subsets overlap, do not sum'
 return s
def protein_rows(c,available,evaluated,which,source,scope,missing):
 rows=[]
 for cl in sorted(c.cluster.unique()):
  a=c[c.cluster==cl];keys=set(a.cell_key);rows.append({'cluster':cl,'n_CD8':len(a),'n_existing_same_cell_ADT_values':len(keys&available),'n_in_previously_evaluated_target_subset':len(keys&evaluated),'coverage_scope':scope,'previous_evaluation_grain':'same-unit/pool case or subset comparison; not whole-cluster protein effect','whole_cluster_protein_effect':'NOT_EVALUATED','missing_or_outside_previous_query':len(keys-available),'missing_interpretation':missing,'source_locator':source,'evidence_grade':'same-source descriptive protein evidence; no identity certification'})
 out(pd.DataFrame(rows),which+'/protein_evidence_coverage.csv');return {r['cluster']:r for r in rows}
def overview_common(c,cl,sets,protein):
 a=c[c.cluster==cl];n=len(a);ref=valuecounts(a.reference_label);source=valuecounts(a.cohort);units=valuecounts(a.sample_key)
 return {'cluster':cl,'n_CD8':n,'reference_label_counts_json':j(ref),'primary_reference_label':next(iter(ref)),'secondary_reference_label':list(ref)[1] if len(ref)>1 else 'NONE_OBSERVED','cohort_counts_json':j(source),'sample_counts_json':j(units),'n_CD8_positive_samples':len(units),'largest_cohort':next(iter(source)),'largest_cohort_fraction':max(source.values())/n,'largest_sample':next(iter(units)),'largest_sample_fraction':max(units.values())/n,'old_and_reference_sets_json':j({s:int(a[s].sum()) for s in sets}),'protein_coverage_json':j(protein[cl]),'interpretation_ceiling':'既有状态与参考依赖工作分类；不重新注释、不确认Tpex、不推断疾病/时间','reference_minor_labels_retained':True}
def human():
 log('Human existing CSV assembly START')
 base='results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/'
 pred=rd('results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/cell_reference_predictions.csv')
 overlay=rd(base+'resume02/tables/cell_source_overlay.csv');check('Human prediction order',pred.barcode.tolist(),overlay.prediction_barcode.tolist());check('Human labels preserved',pred.author_label.tolist(),overlay.prediction_author_label.tolist())
 check('Human cells',len(pred),16323);check('Human keys',pred.barcode.nunique(),16323)
 c=pd.DataFrame({'cell_key':pred.barcode,'cluster':pred.cluster.astype(str),'cohort':pred.dataset,'reference_label':pred.author_label,'sample_key':overlay.source_unit_key,'candidate127':yes(overlay.reviewed_in_candidate127),'supporting473':yes(overlay.reviewed_in_supporting473),'reference_TPEX':pred.author_label.eq('CD8.TPEX'),'old_mapping_working_unit':pred.working_unit_id,'new_reviewed_working_unit':overlay.reviewed_working_unit_id,'donor_evidence':overlay.reviewed_donor_evidence})
 sets=['candidate127','supporting473','reference_TPEX'];[check('Human '+x,int(c[x].sum()),n) for x,n in zip(sets,[127,473,18])];check('Human cluster count',c.cluster.nunique(),11);check('Human old sets disjoint',int((c.candidate127&c.supporting473).sum()),0)
 s=rd(base+'delivery01/tables/sample_distribution.csv');clinical=rd('results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/tables/sample_clinical_sidecar.csv');check('Human clinical key unique',clinical.sample_key.nunique(),54)
 s=s.rename(columns={'source_unit_key':'sample_key'});s=s.merge(clinical.add_prefix('clinical_'),left_on='sample_key',right_on='clinical_sample_key',validate='one_to_one',how='left',sort=False)
 check('Human registered samples',len(s),54);check('Human positive CD8 samples',int((s.n_CD8>0).sum()),49)
 s['species']='Human';s['cohort_study']=s.dataset;s['sample_unit_key']=s.sample_key;s['organization_site']=s.tissue_site;s['platform']=s.assay_type;s['enrichment']=s.enrichment_status;s['individual_id']=s.donor_id;s['ID_nature']=s.donor_evidence;s['pool_size']=s.n_known_individual_donors_in_pool;s['pool_membership_knownness']=np.where(s.unit_type.eq('pooled_sample'),'pool size may be known; cell-to-individual NOT_RESOLVED','NOT_APPLICABLE_OR_UNREPORTED')
 s['sample_individual_relation']='按已reviewed donor证据连接；同donor多sample不增独立n';s['technical_replicate']=s.clinical_technical_replicate_relation;s['independence_evidence']=s.donor_evidence;s['diet_stage']='NOT_REPORTED';s['treatment']=s.clinical_treatment;s['condition_source']='reviewed metadata gate; clinical supplement does not override';s['source_locator']='reports/HUMAN-CLINICAL-METADATA-TRACE-01_controller_acceptance_v1.md; '+base+'delivery01/tables/sample_distribution.csv'
 s['unresolved_fields']='逐sample临床/治疗与独立性按原evidence；UNKNOWN不证明不独立'
 s.loc[s.dataset.eq('GSE314596'),'unresolved_fields']='sampleID不是donor；26/27/29不闭合；sample10无同名GSM；condition/treatment UNKNOWN；人口学碰撞不用于合并或证明独立'
 s=enrich_samples(c,s,sets,'human');out(s,'human/sample_comparability.csv')
 out(c,'human/cell_key_crosswalk.csv')
 donor=rd(base+'delivery01/tables/donor_pool_distribution.csv');check('Human donor_pool_working rows',len(donor),44);check('Human donor_pool_sum',int(donor.n_CD8.sum()),16323);donor['unit_interpretation']='44 rows are not44 donors; rca naming/design grouping not direct patientID';out(donor,'human/donor_pool_working_summary.csv')
 levels=['CD8.NaiveLike','CD8.CM','CD8.EM','CD8.TEMRA','CD8.TPEX','CD8.TEX','CD8.MAIT','NA'];long_tables(c,s,'human',levels)
 # Exact existing protein availability union only, no protein value analysis.
 adt_rel='results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/tables/ADT_whole_atlas_existing_coverage.csv';avail=set();states={}
 for chunk in pd.read_csv(use(adt_rel),encoding='utf-8',keep_default_na=False,usecols=['barcode','value_available','coverage_status'],chunksize=60000):
  avail.update(chunk.loc[yes(chunk.value_available),'barcode']);
  for name,z in chunk.groupby('coverage_status'):states.setdefault(name,set()).update(z.barcode)
 check('Human existing ADT7149',len(avail),7149)
 targets=rd('results/HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01/tables/target_index.csv');evaluated=set(targets.barcode);check('Human evaluated reference18 ADT subset',len(evaluated),8)
 pc=protein_rows(c,avail,evaluated,'human',adt_rel+'; HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01/tables/target_index.csv','7149 prior19protein values; 8/18 specifically described, not atlas-total coverage','其余有NOT_EVALUATED/无route/未映射；不是蛋白阴性')
 out(pd.DataFrame([{'coverage_status':k,'unique_cells':len(v),'scope':'status can span marker/layer; do not sum without checking disjointness'} for k,v in states.items()]),'human/protein_availability_status_inventory.csv')
 out(targets,'human/previously_evaluated_ADT_target_subset.csv')
 summary=rd('results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/tables/cluster_state_summary.csv');literature=rd('results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/tables/cluster_literature_evidence_v2.csv');summary.cluster=summary.cluster.astype(str);literature.cluster=literature.cluster.astype(str)
 out(literature,'human/reused_cluster_marker_program_evidence.csv')
 rows=[]
 for cl in sorted(c.cluster.unique(),key=int):
  z=summary[summary.cluster==cl].iloc[0];a=pred[pred.cluster.astype(str)==cl];row=overview_common(c,cl,sets,pc);check('Human cluster source n '+cl,int(z.n),row['n_CD8'])
  row.update(original_working_annotation=z.frozen_label,original_state_overlay=z.frozen_state,accepted_working_interpretation=z.working_interpretation,marker_program_evidence_json=j(literature[literature.cluster==cl][['explanation','canonical_quantitative','programs','pair','pair_both','pair_denominator','missing_evidence']].to_dict('records')),marker_program_source='human/reused_cluster_marker_program_evidence.csv; original canonical/pair/old program scopes preserved',lineage_overlay_json=j(valuecounts(a.cd8_lineage_resolution_reviewed_v1)),NK_boundary_n=int(yes(a.cd8_NK_like_boundary_reviewed_v1).sum()),cycling_IFN_activation_context=z.frozen_state,within_cluster_conflicts=z.boundary,old_unknown_working_unit_cells=int(z.unknown_unit_cells),current_source_sample_unresolved_n=int((c[c.cluster==cl].sample_key=='').sum()),missing_evidence='SPRY1 canonical NOT_EVALUATED; CXCL13/TRAV1-2 absent canonical; same RNA not independent proof; clinical/ADT evaluation scope constrained')
  rows.append(row)
 out(pd.DataFrame(rows),'human/all_cluster_state_overview.csv')
 proposals=rd('results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/tables/comparison_feasibility.csv');pr=[]
 for z in proposals.to_dict('records'):
  mask=s.dataset.map(lambda x:x in z['dataset_scope']);ss=s[mask] if mask.any() else s
  z.update(sample_keys_json=j(ss.sample_key.tolist()),frozen_CD8_denominator=int(ss.n_CD8.sum()),unit_count=len(ss),replicate_unit='sample then reviewed donor/pool/working relationship; not cell n',answerable='全部原群及参考工作类在已采样CD8内的描述；原临床可比较性条件',not_answerable='当前不执行疾病效应、显著性或Tpex身份鉴定',execution_authorized=False);pr.append(z)
 pr.append({'dataset_scope':'GSE314596','route':'优先同working-unit描述C6 naive/Tcm与C0/1 GZMK状态，逐单位保留C8 cycling/C10 IFN覆盖','comparison_status':'PROPOSED_DESCRIPTIVE_ONLY','sample_keys_json':j(s.loc[s.dataset.eq('GSE314596'),'sample_key'].tolist()),'frozen_CD8_denominator':13330,'replicate_unit':'26 working samples, not verified donors','answerable':'已有多marker/program在普通记忆/激活背景中的异同与来源依赖','not_answerable':'疾病/患者效应或独立身份认证','remaining_requirement':'另行冻结比较量和单位汇总；仅现成证据，不新评分','execution_authorized':False})
 out(pd.DataFrame(pr),'human/proposed_comparisons.csv');log('Human tables COMPLETE')
 return c,s,rows
def mouse():
 log('Mouse existing CSV assembly START')
 rel='results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01/delivery/tables/per_cell_reference_map.csv';p=rd(rel)
 c=pd.DataFrame({'cell_key':p.cell_key,'cluster':p.original_cluster.astype(str),'cohort':p.original_cohort,'sample_key':p.original_cohort.astype(str)+'::'+p.original_registered_unit.astype(str),'reference_label':p.refmap01_author_label,'broad315':yes(p.layer_L2_memory_preserving_exploratory),'context15':yes(p.layer_L3_memory_checkpoint_context),'joint13':yes(p.layer_old_joint_unchanged),'historical_KEEP70':yes(p.refmap01_in_original70),'reference_Tpex':p.refmap01_author_label.eq('CD8_Tpex'),'gamma_review95':p.layer_lineage_review.eq('ENTRY_CONFLICT_REVIEW_HOLD')})
 sets=['broad315','context15','joint13','historical_KEEP70','reference_Tpex','gamma_review95'];check('Mouse cells',len(c),1757);check('Mouse keys',c.cell_key.nunique(),1757);check('Mouse clusters',c.cluster.nunique(),8)
 [check('Mouse '+x,int(c[x].sum()),n) for x,n in zip(sets,[315,15,13,70,2,95])]
 base='results/MA_U1_v1/run01/';s=rd(base+'MA_U1_v1_comparability_units.csv');s['sample_key']=s.cohort_id+'::'+s.unit_id;s['n_CD8']=pd.to_numeric(s.n_CD8_KEEP);s['species']='Mouse';s['cohort_study']=s.cohort_id;s['sample_unit_key']=s.sample_key;s['organization_site']=s.tissue_raw;s['condition_analysis']=s.condition_analysis_candidate;s['condition_source']=s.source_record;s['individual_id']=s.mouse_id;s['ID_nature']=s.biological_unit_type;s['pool_membership_knownness']=s.pool_independence;s['sample_individual_relation']=s.membership_evidence;s['technical_replicate']=s.technical_replicate_group;s['independence_evidence']=s.membership_evidence;s['diet_treatment_stage']=s.diet.astype(str)+';'+s.intervention.astype(str)+';'+s.feeding_regimen_context.astype(str);s['source_locator']=base+'MA_U1_v1_comparability_units.csv; MA-U1_controller_acceptance_v1.md';s['unresolved_fields']=s.nonestimable_reason
 s=enrich_samples(c,s,sets,'mouse');check('Mouse registeredunits',len(s),29);out(s,'mouse/sample_comparability.csv');out(c,'mouse/cell_key_crosswalk.csv')
 source=rd(base+'MA_U1_v1_source_mapping.csv');overlay=rd('results/tables/MA-U1_source_identifier_overlay_v1.csv');out(source,'mouse/technical_source_relationships.csv');out(overlay,'mouse/reviewed_source_identifier_overlay.csv');out(rd(base+'MA_U1_v1_biological_membership.csv'),'mouse/donor_pool_working_summary.csv')
 levels=['CD8_Tex','CD8_Tpex','CD8_EffectorMemory','CD8_EarlyActiv','CD8_NaiveLike','CD4_NaiveLike','Tfh','Th1','Treg','NA'];long_tables(c,s,'mouse',levels)
 roles=rd('results/MA_ID_ADT_EXPLORATORY_01_v1/run01/tables/cell_role_prelock.csv');check('Mouse ADT unique',roles.cell_key.nunique(),607);available=set(roles.cell_key);evaluated=set(roles.loc[yes(roles.target),'cell_key']);check('Mouse ADT main target subset',len(evaluated),106)
 pc=protein_rows(c,available,evaluated,'mouse','results/MA_ID_ADT_EXPLORATORY_01_v1/run01/tables/cell_role_prelock.csv','607 exact ADT keys; main broad target description106 nested; not all607 formal phenotype analysis','F7 TCRgd NOT_MEASURED; other unlinked cells not negative; counts0 not background-calibrated negative')
 out(roles[['cell_key','cohort','cluster','registered_unit','library','lineage_review','L2','target','view_N','view_M','view_A']],'mouse/existing_ADT_role_coverage.csv')
 scores=rd('results/MA_S1_v1/run01/tables/cell_program_scores.csv');scores.cluster=scores.cluster.astype(str);check('Mouse existing scores exact keys',set(scores.cell_key),set(c.cell_key))
 descriptions=['cytotoxic/GZMK相关程序','naive/Tcm及memory，叠加IEG','GZMK/checkpoint/activation，强来源集中','memory相关，不能据此定Tpex','cycling叠加，不是独立谱系','naive/Tcm、memory-support与activation overlap','naive/Tcm及memory/IEG，强来源集中','IFN叠加，小群GZMK/cytotoxic背景']
 rows=[];evidence=[]
 for cl in sorted(c.cluster.unique(),key=int):
  row=overview_common(c,cl,sets,pc);z=scores[scores.cluster==cl];old=p[p.original_cluster.astype(str)==cl];program=[]
  for col in [x for x in scores if x.endswith('_score')]:
   v=pd.to_numeric(z[col],errors='coerce');entry={'cluster':cl,'program':col,'n_total':len(z),'n_evaluable':int(v.notna().sum()),'median':v.median(),'mean':v.mean(),'scale':'existing MA-S1 native UCell2.14.0 maxRank1500; not new scoring','source_locator':'results/MA_S1_v1/run01/tables/cell_program_scores.csv'};evidence.append(entry);program.append(entry)
  flags={col:valuecounts(old[col]) for col in old if col.startswith('flags_') and col.endswith('_high')}
  row.update(original_working_annotation=descriptions[int(cl)],marker_program_evidence_json=j(program),marker_program_source='MA-S1 accepted program values only; no per-gene detection inferred from averages',lineage_overlay_json=j(valuecounts(old.layer_lineage_review)),cycling_IFN_activation_overlay_json=j(flags),within_cluster_conflicts='全部reference minor labels保留；γδ、ambient/NK等原flag不删除；source集中度见本行',existing_original_boundary_json=j(valuecounts(old.layer_joint_reviewed_overlay)),missing_evidence='同源RNA不构成独立验证；Cochain/Winkels γδ未评价；protein覆盖≠全cluster效应；pool独立性未闭合')
  rows.append(row)
 out(pd.DataFrame(rows),'mouse/all_cluster_state_overview.csv');out(pd.DataFrame(evidence),'mouse/existing_program_by_cluster.csv')
 hist=rd('results/MA_GDT_ALIAS_TR1_v1/run02/tables/targeted_70_9_13_shadow.csv');check('Mouse historical9 retained',int(hist.set_name.eq('original9').sum()),9);check('Mouse historical9 outside',len(set(hist.loc[hist.set_name.eq('original9'),'cell_key'])&set(c.cell_key)),0);out(hist,'mouse/historical_70_9_13_preserved.csv')
 comparisons=rd(base+'MA_U1_v1_comparability_contrasts.csv');out(comparisons,'mouse/reused_reviewed_contrast_assessments.csv');pr=[]
 for z in comparisons.to_dict('records'):
  ss=s[s.cohort_id==z['cohort_id']];z.update(sample_keys_json=j(ss.sample_key.tolist()),frozen_CD8_denominator=int(ss.n_CD8.sum()),replicate_unit='原registered unit/pool，技术lane不增n；未知独立性不证明不独立',execution_authorized=False,proposed_next_action='先只描述全部8群/参考类组成并列来源设计限制；正式效应需另立可接受独立性/estimand门禁');pr.append(z)
 pr.append({'contrast_id':'Wang_ATLO_and_plaque_state_profiles','cohort_id':'Wang2023','groups':'ATLO separately; plaque separately','disposition':'DESCRIPTIVE_ONLY','sample_keys_json':j(s.loc[s.cohort_id.eq('Wang2023'),'sample_key'].tolist()),'frozen_CD8_denominator':566,'replicate_unit':'6 source units; not6 verified mice','allowed_claim':'逐组织来源描述C0/2/7与C1/3/5/6程序及全部参考标签','forbidden_claim':'ATLO到plaque的时间/病程/疾病效应；Tpex确认','proposed_next_action':'如另授权，复用现成程序先做组织内unit一致性描述，保持13/2及95review；不新增评分','execution_authorized':False})
 out(pd.DataFrame(pr),'mouse/proposed_comparisons.csv');log('Mouse tables COMPLETE');return c,s,rows
def main():
 OUT.mkdir(parents=True,exist_ok=False);S.mkdir();start=time.time();log('START local descriptive execution PID='+str(os.getpid()))
 dump({'pid':os.getpid(),'start_utc':pd.Timestamp.now(tz='UTC').isoformat(),'status':'RUNNING','workers':1,'threads':1,'reason':'CSV joins/counts and one streamed coverage table; serial avoids unnecessary memory/process overhead','budget_CPU':4,'budget_GiB':4,'python':sys.version,'pandas':pd.__version__,'SSH':0,'RDS_reads':0},'shared/start_receipt.json')
 try:
  task='reports/tasks/CD8-STATE-COMPARABILITY-01_executor_task_v1.md';check('frozen taskbook hash',sha(use(task)),'93d9c874157f8af952eb29af9a02b483e788eec1a7b83179a904f8c17476f646');js('results/tables/CD8-STATE-COMPARABILITY-01_task_freeze_v1.json');text('AGENTS.md');text('PROJECT_CURRENT.md');use('STATUS.md','historical control unchanged')
  reports=['HUMAN-CD8-REFERENCE-MAP-01','HUMAN-CD8-STATE-REFERENCE-01','HUMAN-REFERENCE18-DISTRIBUTION-01','HUMAN-CLINICAL-METADATA-TRACE-01','HUMAN-REFERENCE18-ADT-DESCRIBE-01','HUMAN-TPEX-CLUSTER-REVIEW-01','HUMAN-CD8-BIOLOGY-01_run05_retry01','MOUSE-CD8-REFERENCE-MAP-01','MA-U1','MA-S1','MA-R2','MA-ID-ADT-EXPLORATORY-01']
  for name in reports:text('reports/'+name+'_controller_acceptance_v1.md')
  text('reports/MA-GDT-ALIAS-TR1_controller_adjudication_v1.md')
  # Authority indexes are read only; no RDS paths are opened.
  for path in ['results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/output_manifest.json','results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/output_manifest.json','results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01/output_manifest_final.json','results/tables/HUMAN-CLINICAL-METADATA-TRACE-01_output_manifest_v1.json','results/HUMAN_REFERENCE18_ADT_DESCRIBE_01_v1/run01/output_manifest.json','results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/mapping01/output_manifest.json','results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/manifest.json']:js(path)
  hc,hs,hr=human();mc,ms,mr=mouse()
  GAPS.extend([{'species':'Human','gap':'26/27/29及sample10未闭合，GSE314596 donor/condition未验证','impact':'不可正式疾病/患者推断；不阻断本轮样本描述','source':'HUMAN-CLINICAL-METADATA-TRACE-01 accepted report'}, {'species':'Human','gap':'旧mapping2611 unknown working units与新54样本crosswalk不同版本','impact':'保留旧字段，仅精确barcode连接新reviewed source，不猜donor','source':'human/cell_key_crosswalk.csv'}, {'species':'Human','gap':'ADT7149现成值覆盖≠全部CD8已测，8/18只为既描述子集','impact':'全群protein effect NOT_EVALUATED','source':'human/protein_evidence_coverage.csv'}, {'species':'Mouse','gap':'29units不是29mouse；G3/G4技术上样，pool成员非重叠未知','impact':'未知不等于已证重叠；不作独立n推断','source':'MA-U1 accepted report'}, {'species':'Mouse','gap':'607ADT键、106广义主描述与2joint嵌套，F7 TCRgd未测','impact':'非全607已正式蛋白分析；NA非阴性','source':'mouse/protein_evidence_coverage.csv'}, {'species':'Mouse','gap':'95review与584γδ不可评价背景保留','impact':'不删细胞，不把无新增冲突写为纯净谱系','source':'MA-GDT-ALIAS-TR1 accepted report'}, {'species':'Both','gap':'Human/Mouse参考类别、程序尺度、组织来源不同','impact':'名字相近不视为等价，更非独立跨物种验证','source':'both reference-map acceptance reports'}])
  out(pd.DataFrame(GAPS),'shared/reuse_gap_inventory.csv')
  for which,ss,rows in [('human',hs,hr),('mouse',ms,mr)]:
   txt=f'# {which}：样本可比较性与全部CD8状态概览\n\n完成{len(ss)}登记样本/单位、{len(rows)}原群，冻结CD8合计{int(ss.n_CD8.sum())}。全部群/参考标签均展示；多数参考标签不覆盖原注释。\n\n'
   for r in rows:txt+=f"- 原群{r['cluster']}：{r['n_CD8']} cells；主要/次要参考工作标签 {r['primary_reference_label']} / {r['secondary_reference_label']}；最大来源比例{r['largest_cohort_fraction']:.1%}，最大sample/unit贡献{r['largest_sample_fraction']:.1%}。详见all_cluster_state_overview.csv原注释、数值证据与缺口。\n"
   txt+='\n可比较性仅为具体下一轮建议；不执行疾病统计。样本先按已核关系汇总到donor/pool/working单位，技术重复不计独立n。覆盖不等于已评价，未评价不等于阴性。新图非必需，本轮复用已验收图链接，未重画。\n\n来源：shared/source_manifest.csv及各表source_locator；建议见proposed_comparisons.csv。\n'
   with (OUT/which/'concise_results_zh.md').open('x',encoding='utf-8') as f:f.write(txt)
  report='''# CD8-STATE-COMPARABILITY-01 执行证据报告

EXECUTION COMPLETE / DESCRIPTIVE COMPARABILITY PACKAGE / AWAITING CONTROLLER REVIEW

## 实际完成
Human和Mouse独立整理现成CSV、已验收临床/单位/marker/program/蛋白覆盖材料。Human16323细胞、11群、54登记样本（49有CD8，5零分母比例NA）；Mouse1757细胞、8群、29登记单位。全部原群、全部参考标签及少数冲突类别保留。未联网、未SSH、未读取RDS/新表达矩阵，未新评分、映射、DE/统计或身份筛选。

Human127/473与18参考TPEX标签保持；新54-sample crosswalk只按barcode连接，旧mapping单位字段另保留，不从barcode推donor。44 donor/pool/working rows不是44donors。GSE131778 rca是命名/设计支持的分组，不是直接patient-ID；GSE317680 P4跨Ctl/Athero仍同一个donor，疾病类别不合并。GSE31459626/27/29和sample10缺口、HF/Stent原码与未知condition不臆解。

Mouse315/15/13、70历史KEEP、外部9HOLD及95review原样保留；2参考Tpex仍只是工作标签，不替换旧13。Wang ATLO/plaque分开；Lavillegrand G3/G4技术上样非独立生物重复；Slenders分选/两主动脉pool与Winkels10主动脉pool保留。未知pool成员不等于已经证明非独立，但当前不能用细胞n代替重复。

## 全状态证据
Human11行概览复用既有canonical marker技术检测分母、程序分布和8pairs；不从程序均值推单基因检测。C2/4 unresolved、C6 naive/Tcm、C7 cytotoxic/NK边界、C8cycling、C10IFN保持。当前样本分布和旧unknown-unit数量分列，避免把历史字段当当前失访。
Mouse8行复用现成native程序值，生成中位数/均值描述而非新评分。C0细胞毒/GZMK，C1记忆/naive+IEG，C2激活/checkpoint/GZMK且来源集中，C3记忆，C4cycling，C5memory/activation，C6naive/IEG且来源集中，C7IFN小群；皆非新注释。全部cluster×sample和cluster×reference长表补零并保留分母。

蛋白覆盖与已评价粒度分列：Human7149有旧19蛋白值的细胞，8/18仅为已描述参考标签子集；Mouse607精确ADT键不等于全607正式生物学分析，106广义主描述与2joint嵌套，F7 TCRgd未测。不填蛋白阴性，不新匹配panel，不将同源ADT当独立来源验证。全cluster蛋白效应未评价则明确NA/NOT_EVALUATED。

## 优先下一轮具体建议（未执行）
1. Human优先在GSE314596同working-unit内描述C6 naive/Tcm相对于C0/1 GZMK状态的既有marker/program差异，同时保持C8cycling/C10IFN覆盖；对象为全部相应原群而非18/127择优筛选。26单位不是26donors，不能作疾病推断；另行冻结具体描述量。
2. Mouse优先分开Wang ATLO和plaque，在各自登记来源内描述8群及参考标签组成/既有程序；保留C2/C6集中度和95review，不把组织对比写成病程。之后仅可考虑Lavillegrand pool-label内的描述一致性，G3/G4作为技术关系而非第二验证队列；正式pool推断仍需另定独立性标准。
3. 任何Human疾病路线须保留各研究既有可估性限制：131778/198750无内部疾病对照，SAP/ACS每条件一pool，314596临床未知，317680极少CD8且Athero只有P4有CD8；不跨研究拼疾病组、不合并CAV/Athero。Mouse单来源/基因型diet混杂同理。当前proposed_comparisons仅建议，未执行检验。

## 交付与局限
输出根results/CD8_STATE_COMPARABILITY_01_v1/run01，human/、mouse/各自完整sample表、全群概览、两个长表、蛋白覆盖、比较建议及中文摘要；shared/包含来源hash、QC、pre/post、真实日志/退出回执及唯一manifest。本报告与脚本纳入最终索引。串行1worker×1线程用于小表与流式覆盖索引，避免进程/内存开销；不修改PROJECT_CURRENT或STATUS。原参考图见各物种正式mapping报告，不为统一风格重画。

资料缺口不是科学阴性；当前只能得到受限可比较性和全状态描述，不确认Tpex、不同物种同名状态不视为等价。最终科学裁决交Controller。完成后停止，不自动执行建议。
'''
  assert not REPORT.exists()
  with REPORT.open('x',encoding='utf-8') as f:f.write(report)
  use(str(Path(__file__)),role='executor actual code')
  post=[]
  for r in SOURCES.values():
   current=sha(ROOT/r['path']);post.append(dict(r,post_sha256=current,unchanged=current==r['sha256']))
  check('all nonadministrative inputs unchanged',all(r['unchanged'] for r in post if Path(r['path']).name not in ['PROJECT_CURRENT.md','AGENTS.md']),True)
  out(pd.DataFrame(SOURCES.values()),'shared/source_manifest.csv');dump(post,'shared/input_pre_post.json');out(pd.DataFrame(QC),'shared/QC.csv')
  log('COMPLETE descriptive only; elapsed_seconds='+str(round(time.time()-start,3)))
  dump({'status':'EXECUTION COMPLETE / DESCRIPTIVE COMPARABILITY PACKAGE / AWAITING CONTROLLER REVIEW','pid':os.getpid(),'exit_code':0,'end_utc':pd.Timestamp.now(tz='UTC').isoformat(),'elapsed_seconds':time.time()-start,'SSH':0,'RDS_reads':0,'new_scores':0,'disease_tests':0},'shared/terminal_receipt.json')
  files=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(OUT.rglob('*')) if p.is_file()]+[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in [REPORT,Path(__file__)]]
  dump({'status':'EXECUTION COMPLETE / DESCRIPTIVE COMPARABILITY PACKAGE / AWAITING CONTROLLER REVIEW','files':files,'self_excluded':True},'shared/output_manifest.json')
 except Exception as e:
  log('FAILED '+repr(e));dump({'pid':os.getpid(),'exit_code':1,'error':repr(e),'traceback':traceback.format_exc()},'shared/error_receipt.json');raise
if __name__=='__main__':main()
