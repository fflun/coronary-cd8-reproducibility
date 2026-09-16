"""Frozen local inventory/coverage only. No RDS, SSH, effects, ranks or scoring."""
from pathlib import Path
import csv,json,hashlib,datetime,collections,math,sys,traceback,os,re
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
MAP=ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01'
P=ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2'
T=P/'collected/original/tables'
AUX=Path('__MACHINE_ROOT_TO_CONFIGURE__/Documents/Codex/2026-09-10/realtime-voice-chat-2/outputs/reference18_feature_review')
ANCHOR=ROOT/'results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/resume01/tables'
TASK=ROOT/'reports/tasks/HUMAN-REFERENCE18-ADT-COVERAGE-01_executor_task_v1.md'
ROLE=ROOT/'results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/reference_role_repaired.csv'
SOURCE='__MACHINE_ROOT_TO_CONFIGURE__/coronary_Tcell/GSE314596_CD8_purified.rds'
PUBLIC=ROOT/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/controller_review_v1/GSE314596_TotalSeqA_Amgen.feature_ref.csv'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(p):
 with p.open(encoding='utf-8-sig',newline='') as f:yield from csv.DictReader(f)
def load(p):return list(rows(p))
def js(p):return json.loads(p.read_text(encoding='utf-8-sig'))
def truth(v):return str(v).upper()=='TRUE'
def write(name,data):
 data=list(data);assert data,name
 path=OUT/name;assert not path.exists(),name
 keys=list(dict.fromkeys(k for r in data for k in r))
 with path.open('w',encoding='utf-8-sig',newline='') as f:
  w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows({k:('NA' if r.get(k) is None else r.get(k,'NA')) for k in keys} for r in data)
def dump(name,data):
 p=OUT/name;assert not p.exists();p.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
def unique(data,key):
 d={r[key]:r for r in data};assert len(d)==len(data),key;return d
def main():
 assert not OUT.exists(),'Preserve existing run: stop instead of overwrite'
 OUT.mkdir(parents=True)
 started=datetime.datetime.now(datetime.timezone.utc).isoformat()
 table_names=['exact_cell_crosswalk','protein_counts_long','protein_data_long','panel_and_layer_inventory','source_ADT_feature_names','source_cell_inventory','source_layer_cell_inventory','source_layer_structure','normalization_and_QC_provenance']
 inputs=[TASK,ROOT/'AGENTS.md',ROOT/'STATUS.md',ROOT/'reports/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_v1.md',ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_freeze_v1.json',MAP/'output_manifest.json',MAP/'tables/cell_reference_predictions.csv',ANCHOR/'descriptive_anchor.csv',ANCHOR/'ADT_whole_atlas_existing_coverage.csv',P/'manifest_complete.json',ROOT/'results/tables/GSE314596_ADT_features.csv',ROOT/'results/tables/human_ADT_exact127_feasibility01_prior_panel_scope.csv',ROLE,ROOT/'results/HUMAN_ADT_COMPARE_01_v1/run01/tables/reference_trace.csv',ROOT/'scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02_extract_v1.R',ROOT/'reports/tasks/HUMAN-ADT-COMPARE-01_executor_task_v1.md',Path(__file__).resolve()]
 inputs += [T/(n+'.csv') for n in table_names]
 inputs += sorted(p for p in AUX.iterdir() if p.suffix.lower() in ['.csv','.json','.md'])
 inputs += [PUBLIC,PUBLIC.with_suffix('.csv.gz'),PUBLIC.parent/'public_panel_fetch_receipt.json']
 pre=[dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p)) for p in inputs]
 dump('input_pre.json',{'task':str(TASK),'inputs':pre,'utc':started,'resource_plan':'Local1worker/1thread; budget2GiB; sequential CSV stream; no server','output_preexisting':False,'RDS_reads':0,'SSH_calls':0})
 ledger=[]
 def check(name,ok,basis):
  ledger.append(dict(check=name,passed=bool(ok),basis=basis));assert ok,name
 oldmanifest=js(P/'manifest_complete.json')['artifacts'];oldhash={str(Path(x['path'])):x for x in oldmanifest}
 check('ADT_manifest_frozen',sha(P/'manifest_complete.json')=='f6252a3895fcd3676c6a93810dbfa6e45d5bd5bb707a87f84f30786f7ee452c2','Prior ADT accepted taskbook fixed manifest hash')
 for n in table_names:
  p=T/(n+'.csv');x=oldhash[str(p)];check('accepted_hash_'+n,sha(p)==x['sha256'] and p.stat().st_size==x['bytes'],'accepted ADT manifest')
 check('mapping_hash',sha(MAP/'tables/cell_reference_predictions.csv')=='bf9f00b5a4f8135d18affa837f2ec2247f078729a6565c529c8e3b6bc2c66ab5','Accepted mapping manifest and controller acceptance')
 cells=unique(load(MAP/'tables/cell_reference_predictions.csv'),'barcode');index=unique(load(AUX/'cell_index.csv'),'barcode')
 targets={b:r for b,r in cells.items() if r['author_label']=='CD8.TPEX'}
 check('18_exact_set',len(targets)==18 and set(targets)==set(index),'accepted author label selection only; display IDs auxiliary')
 check('18_neither',all(r['legacy_membership']=='neither' for r in targets.values()),'No membership conversion')
 check('aux_index_matches',all(all(targets[b][k]==v for k,v in r.items() if k!='cell_label') for b,r in index.items()),'Exact fields including cluster/unit/reference label; no new labels')
 check('C01_C18',set(r['cell_label'] for r in index.values())=={f'C{i:02d}' for i in range(1,19)},'Unique display labels')
 q=unique(load(T/'exact_cell_crosswalk.csv'),'barcode');inventory=unique(load(T/'source_cell_inventory.csv'),'source_barcode')
 roles=unique(load(ROLE),'barcode')
 coverage=collections.defaultdict(list)
 for r in rows(ANCHOR/'ADT_whole_atlas_existing_coverage.csv'):
  if r['barcode'] in targets:coverage[r['barcode']].append(r)
 layerkeys=collections.defaultdict(set)
 for r in rows(T/'source_layer_cell_inventory.csv'):
  k=(r['assay'],r['layer']);assert r['source_barcode'] not in layerkeys[k];layerkeys[k].add(r['source_barcode'])
 full=[r['source_feature'] for r in rows(T/'source_ADT_feature_names.csv')]
 hist=[r['x'] for r in rows(ROOT/'results/tables/GSE314596_ADT_features.csv')]
 check('full_panel_unique_and_history',len(full)==len(set(full)) and full==hist,'Complete source feature inventory vs historical feature list, including order')
 public=load(PUBLIC)
 check('public_panel_279',len(public)==279 and all(r['feature_type']=='Antibody Capture' for r in public),'Public original feature reference; controller fetched, local read only')
 check('public_priority_absent',not any(r[k].upper() in ['TCF1','TCF7','TOX'] for r in public for k in ['id','name']),'Exact original panel id/name; does not cover unpublished experiments')
 public_links=[]
 for pos,r in enumerate(public):
  exact=[f for f in full if f==r['name']]
  # Candidate rendering audit only: never use inferred suffix semantics to extract/rename proteins.
  rendered=re.sub(r'[^A-Za-z0-9_.]','.',r['name'])
  possible=[f for f in full if f in [rendered,rendered+'.1']]
  public_links.append(dict(public_row=pos+1,public_id=r['id'],public_name=r['name'],feature_type=r['feature_type'],same_position_source_feature=full[pos],exact_name_hits=';'.join(exact) or 'NA',rendering_candidate_hits=';'.join(possible) or 'NA',same_position_rendering_compatible=full[pos] in possible,relation_status='EXACT_NAME_MATCH' if len(exact)==1 else 'NAME_RENDERING_CANDIDATE_NOT_CERTIFIED_ALIAS' if len(possible)==1 else 'UNRESOLVED_OR_AMBIGUOUS',binding_used_for_values=False,source=str(PUBLIC),interpretation='Suffix/punctuation rendering not proven pipeline provenance; retained original tokens; no new aliases assigned'))
 write('public_panel_source_name_audit.csv',public_links)
 pan=load(T/'panel_and_layer_inventory.csv');selected={r['source_feature']:r['requested_marker'] for r in pan if truth(r['feature_in_assay'])}
 check('19_selected',len(selected)==19,'Only already exported 19, not full assay')
 panel=[]
 for i,f in enumerate(full,1):
  control=any(s in f for s in ['Mouse.IgG','Rat.IgG','Hamster.IgG'])
  complex_label=(not f.endswith('.1')) and f not in selected and not control
  panel.append(dict(source_feature_index=i,source_feature=f,feature_in_assay=True,selected_for_prior_value_export=f in selected,requested_marker=selected.get(f),counts_layer_exists=('ADT','counts') in layerkeys,data_layer_exists=('ADT','data') in layerkeys,value_export_status='EXISTING_19_VALUE_EXPORT' if f in selected else 'NOT_SELECTED_NO_VALUES_READ',label_status='DOCUMENTED_PRIOR_PANEL_MAPPING' if f in selected else 'RAW_LABEL_CONTROL' if control else 'RAW_COMPLEX_LABEL_NO_ALIAS_ASSUMPTION' if complex_label else 'RAW_SOURCE_FEATURE_NOT_ALIAS_NORMALIZED',control_label=control,source_evidence=str(T/'source_ADT_feature_names.csv'),mapping_evidence=str(T/'panel_and_layer_inventory.csv') if f in selected else 'NA'))
 write('full_source_panel_inventory.csv',panel)
 priority=[dict(priority='TCF1/TCF7',exact_tokens='TCF1;TCF7;TCF1.1;TCF7.1',hits=';'.join(f for f in full if f in ['TCF1','TCF7','TCF1.1','TCF7.1']) or 'NA',status='NO_EXACT_OR_DOCUMENTED_ALIAS_HIT_IN_SOURCE_INVENTORY',interpretation='No TCF1 protein claim from TCF7 RNA; experimental panel measurement remains UNKNOWN; no undocumented aliases assigned'),dict(priority='TOX',exact_tokens='TOX;TOX.1',hits=';'.join(f for f in full if f in ['TOX','TOX.1']) or 'NA',status='NO_EXACT_OR_DOCUMENTED_ALIAS_HIT_IN_SOURCE_INVENTORY',interpretation='No assay feature hit does not prove experiment never measured TOX')]
 for r in panel:
  priority.append(dict(priority=r['requested_marker'] if r['selected_for_prior_value_export'] else r['source_feature'],exact_tokens=r['source_feature'],hits=r['source_feature'],status='EXPORTED_19' if r['selected_for_prior_value_export'] else 'CONTROL_LABEL_PRESENT_VALUES_NOT_EXPORTED' if r['control_label'] else 'OTHER_SOURCE_FEATURE_PRESENT_VALUES_NOT_EXPORTED',interpretation='Inventory only; no new values, alias conversion, or positive/negative assignment',evidence=r['source_evidence']))
 priority.append(dict(priority='NCR1',exact_tokens='NCR1;NCR1.1',hits='NA',status='NO_SOURCE_FEATURE_HIT',interpretation='NCR3.1 is not a substitute; experimental absence not established'))
 write('priority_panel_audit.csv',priority)
 # Stream existing numeric records; retain target values only, background availability keys only.
 measured=collections.defaultdict(set);values=[];target_by_key={};seen=collections.defaultdict(set)
 for kind in ['counts','data']:
  source=T/f'protein_{kind}_long.csv'
  for n,r in enumerate(rows(source),2):
   b=r['barcode'];key=(r['source_feature'],r['layer_kind']);assert key not in seen[b];seen[b].add(key)
   observed=r['availability_status'] in ['OBSERVED_ZERO','OBSERVED_NONZERO']
   if observed:
    assert r['value']!='NA' and math.isfinite(float(r['value']));measured[b].add(key)
   else:assert r['value']=='NA'
   if b in targets and observed:
    z=dict(r,cell_label=index[b]['cell_label'],source_path=str(source),source_csv_row=n);values.append(z);target_by_key[(b,*key)]=r
 check('all_query_layer_keys',len(seen)==len(q) and all(len(s)==38 for s in seen.values()),'11265 prior query ×19 proteins×2 layers; missing not zeros')
 available={b for b in targets if len(measured[b])==38}
 check('eight_not_forced_summary',len(available)==8 and len(values)==304 and len(target_by_key)==304,'Computed from original two long tables')
 aux_values=[r for r in rows(AUX/'ADT_existing_values18.csv') if r['availability_status'] in ['OBSERVED_ZERO','OBSERVED_NONZERO']]
 check('304_existing_values_exact',len(aux_values)==304 and all(all(target_by_key[(r['barcode'],r['source_feature'],r['layer_kind'])][k]==v for k,v in r.items() if k!='cell_label') for r in aux_values),'Exact source value strings and original metadata/layer; no rescaling')
 write('existing_8cell_values_audit.csv',sorted(values,key=lambda r:(r['cell_label'],r['layer_kind'],r['requested_marker'])))
 traces=[]
 for b in sorted(targets,key=lambda b:index[b]['cell_label']):
  m=targets[b];old=q.get(b);route=m['dataset']=='GSE314596';sourcekey=old['source_query_barcode'] if old and route else b.removeprefix('atlas_GSE314596_') if route else None
  hit=inventory.get(sourcekey);sourceunit=hit['source_unit'] if hit else None;unitmatch=sourceunit==m['working_unit_id'] if hit else None
  if hit:check('unit_'+index[b]['cell_label'],unitmatch,'source inventory sampleID vs current frozen query working_unit')
  if b in available:status='EXISTING_VALUES_19_BOTH_LAYERS';gap='NONE';plan='No extraction needed; separate future comparison authorization required'
  elif old is None:status='NOT_EVALUATED_IN_PRIOR_QUERY';gap='OLD_QUERY_SCOPE';plan='Append exact barcode only under new extraction authorization; source/layer inventory hit is feasibility, not recovered values' if hit else 'No authorized source route in this dataset; source discovery requires separate authorization' if not route else 'Source key absent; first resolve source provenance without fuzzy matching'
  elif not route:status='NO_AUTHORIZED_SOURCE_ROUTE';gap='DATASET_SOURCE_ROUTE';plan='No current source available; any source discovery requires separate authorization'
  elif not hit:status='NOT_MAPPED_IN_AUTHORIZED_SOURCE';gap='SOURCE_BARCODE_ABSENT';plan='Exact key absent from complete authorized source inventory; inspect documented upstream provenance only if separately authorized; no suffix guessing'
  else:status='LAYER_OR_VALUE_EXPORT_GAP';gap='LAYER_OR_VALUE';plan='Inspect exact authorized source layer only after separate permission'
  recover='EXISTING_NO_READ_NEEDED' if b in available else 'EXACT_SOURCE_AND_BOTH_LAYERS_PRESENT_EXTRACTION_NOT_AUTHORIZED' if hit and sourcekey in layerkeys[('ADT','counts')] and sourcekey in layerkeys[('ADT','data')] else 'NOT_RECOVERABLE_FROM_CURRENT_SOURCE_INVENTORY' if route else 'UNKNOWN_NO_AUTHORIZED_ROUTE'
  trace=dict(cell_label=index[b]['cell_label'],barcode=b,author_label=m['author_label'],cluster=m['cluster'],legacy_membership=m['legacy_membership'],dataset=m['dataset'],query_sample_batch=m['sample_batch'],query_working_unit=m['working_unit_id'],source_barcode=sourcekey,source_unit=sourceunit,source_query_unit_equal=unitmatch,prior_query_included=old is not None,route='EXISTING_GSE314596_SOURCE' if route else 'NO_AUTHORIZED_SOURCE_ROUTE',exact_source_inventory_hit=bool(hit) if route else None,ADT_counts_layer_cell=sourcekey in layerkeys[('ADT','counts')] if route else None,ADT_data_layer_cell=sourcekey in layerkeys[('ADT','data')] if route else None,available_proteins=len(measured[b])//2 if b in available else 0,available_cell_marker_layer_values=len(measured[b]),coverage_status=status,gap_stage=gap,recoverability=recover,minimal_plan=plan,proposed_object=SOURCE if route else None,proposed_scope='Exact named barcode; ADT existing counts/data of original19; no other cells/assays; NEW_AUTHORIZATION_REQUIRED' if recover.startswith('EXACT_SOURCE') else None,existing_coverage_status=';'.join(sorted({r['coverage_status'] for r in coverage[b]})),source_key_rule='Existing accepted one-prefix mapping, never suffix inference' if route else 'NOT_APPLICABLE',source_evidence=str(T/'exact_cell_crosswalk.csv')+';'+str(T/'source_cell_inventory.csv')+';'+str(T/'source_layer_cell_inventory.csv'))
  traces.append(trace)
 write('cell_coverage_trace.csv',traces)
 source_units=collections.Counter(r['source_unit'] for r in traces if r['barcode'] in available)
 query_units=collections.Counter(r['query_working_unit'] for r in traces if r['barcode'] in available)
 check('unit_counts_self_consistent',sum(source_units.values())==8 and source_units==query_units,'Source and current working-unit counted independently')
 # Existing measured same-unit backgrounds, target exclusion, old roles retained as biased proxy context.
 refs=[];exclusions=[]
 for b,z in q.items():
  if z['source_unit'] not in source_units or len(measured[b])!=38:continue
  if b not in cells:raise AssertionError('Prior query outside frozen atlas')
  m=cells[b];rr=roles.get(b)
  if b in targets:exclusions.append(dict(barcode=b,cell_label=index[b]['cell_label'],source_unit=z['source_unit'],reason='CURRENT_REFERENCE18_SELF_EXCLUSION'));continue
  rolebits={k:bool(rr and truth(rr['eligible']) and truth(rr[k]) and m['legacy_membership']=='neither') for k in ['N','M','A']}
  if rr:check('role_unit_'+b,rr['unit_id']==z['source_unit'],'Old role unit/source identity equality')
  refs.append(dict(barcode=b,source_barcode=z['source_barcode'],source_unit=z['source_unit'],query_working_unit=m['working_unit_id'],dataset=m['dataset'],frozen_cluster=m['cluster'],frozen_broad_state=m['cd8_broad_annotation_reviewed_v1'],frozen_state=m['cd8_state_reviewed_v1'],old_working_class=rr['working_class'] if rr else None,legacy_membership=m['legacy_membership'],old_eligible=truth(rr['eligible']) if rr else None,old_N_raw=truth(rr['N']) if rr else None,old_M_raw=truth(rr['M']) if rr else None,old_A_raw=truth(rr['A']) if rr else None,old_N_eligible=rolebits['N'],old_M_eligible=rolebits['M'],old_A_eligible=rolebits['A'],old_fixed_reference630=truth(z['fixed_reference630']),counts_marker_n=19,data_marker_n=19,reference_basis='AVAILABLE_BACKGROUND_INDEX_ONLY; not selected by protein; old N/M/A candidate-specific and potentially overlapping',target_cells_same_unit=';'.join(r['cell_label'] for r in traces if r['barcode'] in available and r['source_unit']==z['source_unit']),source_evidence=str(T/'exact_cell_crosswalk.csv')+';'+str(ROLE)))
 check('refs_unique_self_excluded',len(refs)==len({r['barcode'] for r in refs}) and not set(r['barcode'] for r in refs)&set(targets),'One unique available background index; 18 excluded')
 write('reference_barcode_index.csv',refs);write('target_self_exclusion.csv',exclusions)
 av=[]
 for target in [r for r in traces if r['barcode'] in available]:
  bg=[r for r in refs if r['source_unit']==target['source_unit']]
  categories={'ALL_EXISTING_MEASURED_BACKGROUND':bg,'NEITHER_BACKGROUND':[r for r in bg if r['legacy_membership']=='neither'],'CANDIDATE127_DESCRIPTIVE_ONLY':[r for r in bg if r['legacy_membership']=='candidate127'],'SUPPORTING473_DESCRIPTIVE_ONLY':[r for r in bg if r['legacy_membership']=='supporting473']}
  for k in ['N','M','A']:categories['OLD_CANDIDATE_SPECIFIC_'+k]=[r for r in bg if r['old_'+k+'_eligible']]
  for c in sorted(set(m['cluster'] for m in cells.values()),key=int):categories['FROZEN_CLUSTER_'+c]=[r for r in bg if r['frozen_cluster']==c]
  for state in sorted({r['frozen_broad_state'] for r in bg}):categories['FROZEN_BROAD_STATE::'+state]=[r for r in bg if r['frozen_broad_state']==state]
  for state in sorted({r['frozen_state'] for r in bg}):categories['FROZEN_STATE::'+state]=[r for r in bg if r['frozen_state']==state]
  for basis,subset in categories.items():
   av.append(dict(cell_label=target['cell_label'],target_barcode=target['barcode'],source_unit=target['source_unit'],query_working_unit=target['query_working_unit'],basis=basis,available_reference_n=len(subset),counts_complete19_n=len(subset),data_complete19_n=len(subset),target18_excluded_in_unit=sum(r['source_unit']==target['source_unit'] for r in exclusions),candidate127_overlap_n=sum(r['legacy_membership']=='candidate127' for r in subset),supporting473_overlap_n=sum(r['legacy_membership']=='supporting473' for r in subset),same_frozen_cluster_n=sum(r['frozen_cluster']==target['cluster'] for r in subset),future_effect='NOT_EXECUTED' if subset else 'NA_NO_AVAILABLE_REFERENCE',interpretation='Coverage only; no sufficient-N gate; old N/M/A are biased candidate-specific proxies, not independent new18 controls'))
 write('reference_availability_by_unit_state.csv',av)
 unitrows=[]
 for u,n in sorted(source_units.items()):
  part=[r for r in refs if r['source_unit']==u]
  unitrows.append(dict(source_unit=u,query_working_unit=u,target_n=n,target_fraction_of_available8=n/8,target_fraction_of_all18=n/18,background_after_excluding18_n=len(part),candidate127_n=sum(r['legacy_membership']=='candidate127' for r in part),supporting473_n=sum(r['legacy_membership']=='supporting473' for r in part),old_N_n=sum(r['old_N_eligible'] for r in part),old_M_n=sum(r['old_M_eligible'] for r in part),old_A_n=sum(r['old_A_eligible'] for r in part),old_N_M_overlap_n=sum(r['old_N_eligible'] and r['old_M_eligible'] for r in part),old_N_A_overlap_n=sum(r['old_N_eligible'] and r['old_A_eligible'] for r in part),old_M_A_overlap_n=sum(r['old_M_eligible'] and r['old_A_eligible'] for r in part),donor_interpretation='WORKING_UNIT_NOT_VERIFIED_DONOR'))
 write('unit_summary.csv',unitrows)
 # Replace hundreds of per-row checks with one explicit complete-unit check in delivery QC.
 rolechecks=[r for r in ledger if r['check'].startswith('role_unit_')]
 ledger[:]=[r for r in ledger if not r['check'].startswith('role_unit_')]
 ledger.append(dict(check='all_old_role_unit_joins',passed=all(r['passed'] for r in rolechecks),basis=f'{len(rolechecks)} old role/source unit comparisons; row count is not biological evidence'))
 post=[dict(path=x['path'],bytes=Path(x['path']).stat().st_size,sha256=sha(Path(x['path'])),unchanged=sha(Path(x['path']))==x['sha256'] and Path(x['path']).stat().st_size==x['bytes']) for x in pre]
 check('input_post_preserved',all(x['unchanged'] for x in post),'All read input records, taskbook and prior scripts preserved')
 dump('input_post.json',{'inputs':post});write('QC.csv',ledger)
 summary={'targets':18,'existing_value_cells':len(available),'full_source_features':len(full),'selected_value_features':len(selected),'unexported_features':len(full)-len(selected),'cell_protein_pairs':152,'cell_protein_layer_values':len(values),'source_units':dict(source_units),'query_units':dict(query_units),'coverage':dict(collections.Counter(r['coverage_status'] for r in traces)),'source_inventory_cells':len(inventory),'prior_query_cells':len(q),'reference_index_n':len(refs),'target_self_excluded_n':len(exclusions),'full_panel_matches_historical_exact_order':True,'RDS_reads':0,'SSH_calls':0,'new_protein_extraction':0,'new_effects_or_scores_or_ranks':0,'old_membership_changed':False}
 dump('summary.json',summary)
 report=['# HUMAN-REFERENCE18-ADT-COVERAGE-01 执行证据','', 'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','', '## 实际核查结果','', f'18个已验收reference CD8.TPEX工作标签保持不变且全部为neither，不构成新candidate。8个已有双层值，5个source单位（非6个）：{dict(source_units)}；sample43为4/8。source单位与当前query working-unit逐个一致，不能当已验证donor。',f'完整source ADT assay清单{len(full)}项，与历史GSE314596清单逐行顺序一致；19项已选择导出，另{len(full)-19}项本轮仅清点名称，不提取新值。未找到TCF1/TCF7或TOX精确feature或已记录别名命中；不能据此断言实验从未测量。原19项的.1映射仅沿用已验收panel，其余标签原样保留。',f'8×19=152个cell-protein组合、counts/data共304值，原值字符串及来源字段与旧记录完全一致。真实零不解释为阴性，未测/未导出/无route分别保留。完整覆盖：{summary["coverage"]}。','', '## 缺口与可找回性','']
 for r in traces:
  if r['barcode'] not in available:report.append(f'- {r["cell_label"]}: {r["coverage_status"]}；source存在={r["exact_source_inventory_hit"]}；{r["recoverability"]}。{r["minimal_plan"]}')
 report+=['','## 参照可行性（不是比较结果）','',f'五个有值source单位中，原已导出的19项双层齐全背景排除18自身后共{len(refs)}个唯一barcode。逐细胞同单位/原cluster/原broad/state及旧N/M/A数量见reference_availability_by_unit_state.csv；全部可审查索引见reference_barcode_index.csv。原127/473交叠单列，只是可能独立描述组，不能默认阴性参照。旧N/M/A由原candidate设计定义、可相互交叠，不能当新18独立对照。','所有数量仅限原11265查询及现成导出，不代表完整source所有可提取CD8，也不代表充分统计功效。source assay有层不等于本地值已导出。没有使用蛋白数值选择/排名参照。','', '## 待统筹者裁决的比较方案（未执行）','', '若另行授权，可对现成8细胞按同source unit分开描述既有CLR（margin2）蛋白组合，counts仅作为原始尺度上下文；优先展示全部已有背景及原RNA群构成，并将127/473和旧N/M/A分开标识。不得跨unit借参照；无参照保持NA，不做细胞级P值/bootstrap、不把单位当donor。当前对象未记录抗体背景QC，不能定义背景以上阳性或绝对阴性。','Controller原文核查转交：研究方法描述sample-wise dsb与isotype controls；这与当前对象commands记录的CLR margin2属于不同证据层。Executor本轮未重查网页，原文核证由Controller提供；不能将现成CLR称dsb/已背景校准，不新增归一化。', 'Controller取得的公开279项feature_ref现已本地核对，id/name未列TCF1/TCF7/TOX；仅限定此公开ADT panel，不推及未公开蛋白实验。原name到source精确命中与仅字符/后缀兼容候选分列public_panel_source_name_audit.csv；未证实的改名链不冒充alias认证，不影响原19项已验收映射。','仅source完整清单已精确证明存在且ADT两层均存在的旧query外细胞，才具有后续定向读取可行性；本轮没有读取或补提取。未命中source或无route者仍保持缺口。完整panel中未导出蛋白只作为未来可行性目录，任何增加指标或读取需新授权。','', '## QC、来源与停止','',f'{len(pre)}项输入pre/post hash及bytes保全；完整键唯一、18闭合、304原值一致、source/query单位一致、参照无18混入检查通过。权威输入及旧task/script/辅助线索hash见input_pre.json/input_post.json，输出hash见output_manifest.json。', '本轮本地1worker/顺序CSV流，0SSH/0RDS/0新增提取/0效应/0排名/0新评分。STATUS未修改，不升级身份，不启动后续分析。数据质量流程用于分母与连接核查；CSV按机器可读单行记录输出，没有创建额外工作簿或图件。','', '建议下一步指令：请统筹者验收覆盖/面板/参照可行性证据，并另行裁决是否开展受限比较或定向补提取。']
 (OUT/'executor_evidence_report_zh.md').write_text('\n'.join(report),encoding='utf-8')
 dump('execution_log.json',{'start_utc':started,'end_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),'pid':os.getpid(),'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','checks_passed':all(r['passed'] for r in ledger),'resource_plan':'1worker/1thread/2GiB; streamed long tables; no RDS; actual Python exit recorded by caller','summary':summary})
 files=[dict(path=p.relative_to(OUT).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(OUT.rglob('*')) if p.is_file()]
 dump('output_manifest.json',{'files':files,'self_excluded':True,'script':str(Path(__file__).resolve()),'script_sha256':sha(Path(__file__).resolve())})
 print(json.dumps(summary,ensure_ascii=False));print('EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW')
if __name__=='__main__':
 try:main()
 except Exception:
  if OUT.exists():
   p=OUT/'error_log.txt'
   if not p.exists():p.write_text(traceback.format_exc(),encoding='utf-8')
  raise
