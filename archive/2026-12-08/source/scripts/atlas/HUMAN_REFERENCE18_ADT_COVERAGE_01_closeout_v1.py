"""Read-back validation and delivery seal, no source expression or scientific re-execution."""
from pathlib import Path
import csv,json,hashlib,collections,datetime
ROOT=Path(__file__).resolve().parents[2];R=ROOT/'results/HUMAN_REFERENCE18_ADT_COVERAGE_01_v1/run01'
def sha(p):
 with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
 with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def put(n,x):
 p=R/n;assert not p.exists();p.write_text(json.dumps(x,ensure_ascii=False,indent=2),encoding='utf-8')
if __name__=='__main__':
 m=json.loads((R/'output_manifest.json').read_text(encoding='utf-8'))
 assert len({x['path'] for x in m['files']})==len(m['files'])
 for x in m['files']:assert sha(R/x['path'])==x['sha256'] and (R/x['path']).stat().st_size==x['bytes']
 pre=json.loads((R/'input_pre.json').read_text(encoding='utf-8'))['inputs']
 assert all(sha(Path(x['path']))==x['sha256'] and Path(x['path']).stat().st_size==x['bytes'] for x in pre)
 assert sha(ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_acceptance_freeze_v1.json')=='1b4dc4bb8474a05a79deda6f9e31d3a57c3679a61b1b4d14e273c671085cff05'
 trace=read(R/'cell_coverage_trace.csv');refs=read(R/'reference_barcode_index.csv');v=read(R/'existing_8cell_values_audit.csv');av=read(R/'reference_availability_by_unit_state.csv')
 assert len(trace)==18 and len({x['barcode'] for x in trace})==18
 targets={x['barcode'] for x in trace};assert all(x['legacy_membership']=='neither' for x in trace)
 assert len(v)==304 and len({(x['barcode'],x['source_feature'],x['layer_kind']) for x in v})==304
 values_n=collections.Counter(x['cell_label'] for x in v);assert set(values_n)=={'C03','C04','C06','C08','C09','C10','C14','C15'} and set(values_n.values())=={38}
 assert len(refs)==len({x['barcode'] for x in refs})==1982 and not targets & {x['barcode'] for x in refs}
 q={x['barcode']:x for x in read(ROOT/'results/HUMAN_ADT_EXACT127_INPUT_01_v1/run02/delivery_recovery02/writer_scope_v2/collected/original/tables/exact_cell_crosswalk.csv')}
 role_mismatch={k:sum((x['old_'+k+'_eligible']=='True')!=(q[x['barcode']]['reference_'+k]=='TRUE') for x in refs) for k in ['N','M','A']}
 assert not any(role_mismatch.values())
 for x in av:
  bg=[r for r in refs if r['source_unit']==x['source_unit']]
  b=x['basis']
  if b=='ALL_EXISTING_MEASURED_BACKGROUND':subset=bg
  elif b=='NEITHER_BACKGROUND':subset=[r for r in bg if r['legacy_membership']=='neither']
  elif b=='CANDIDATE127_DESCRIPTIVE_ONLY':subset=[r for r in bg if r['legacy_membership']=='candidate127']
  elif b=='SUPPORTING473_DESCRIPTIVE_ONLY':subset=[r for r in bg if r['legacy_membership']=='supporting473']
  elif b.startswith('OLD_CANDIDATE_SPECIFIC_'):subset=[r for r in bg if r['old_'+b[-1]+'_eligible']=='True']
  elif b.startswith('FROZEN_CLUSTER_'):subset=[r for r in bg if r['frozen_cluster']==b.removeprefix('FROZEN_CLUSTER_')]
  elif b.startswith('FROZEN_BROAD_STATE::'):subset=[r for r in bg if r['frozen_broad_state']==b.split('::',1)[1]]
  elif b.startswith('FROZEN_STATE::'):subset=[r for r in bg if r['frozen_state']==b.split('::',1)[1]]
  else:raise AssertionError(b)
  assert len(subset)==int(x['available_reference_n'])
  assert x['future_effect']==('NOT_EXECUTED' if subset else 'NA_NO_AVAILABLE_REFERENCE')
 qc={'status':'PASS_FOR_LOCAL_COVERAGE_DELIVERY','input_hashes_rechecked':len(pre),'original_output_files_rechecked':len(m['files']),'reference_rows':len(refs),'availability_rows_reconciled':len(av),'old_N_M_A_vs_original_crosswalk_mismatch':role_mismatch,'existing_value_rows':len(v),'RDS_reads':0,'SSH_calls':0,'new_effects':0,'source_name_rendering_unresolved':['HLA-E / HLA-E.1','MICA_MICB / MICA-MICB','HLA_DR / HLA-DR'],'unresolved_scope':'Public name rendering provenance only; no new value mapping attempted','resource_limit':'2GiB budget; single worker; original process peak memory NOT_MEASURED; no enforced-limit claim','utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
 put('delivery_readback_QC.json',qc)
 put('actual_execution_exit.json',{'script':'scripts/atlas/HUMAN_REFERENCE18_ADT_COVERAGE_01_executor_v1.py','exit_code':0,'observed_tool_chunk':'2748fd','wall_time_seconds':4.0328265,'basis':'Actual exec_command return; not inferred from output existence'})
 supplemental='''# 交付补充与未闭合项

主报告：executor_evidence_report_zh.md。正式输出路由：output_manifest_v2.json；原output_manifest.json保留为主体完成时点清单。

公开panel与source命名审查：28个精确name命中，248个仅字符/后缀兼容候选，3项未闭合为HLA-E/HLA-E.1、MICA_MICB/MICA-MICB、HLA_DR/HLA-DR。这里只报告命名来源链未证实，不代表蛋白缺失或生物学冲突。没有按这些候选新增映射或取值，原19项沿用已验收映射。

当前可审查背景1982个，含1952 neither、30原candidate127、0 supporting473。30个候选必须单列描述，不能默认作为negative reference。旧N/M/A与原exact_cell_crosswalk逐个比对一致，交叠数在unit_summary.csv。

C18在source与ADT两层清单中存在，但仍无本轮导出值，不计入8个可评价细胞。C17在当前source未命中；不得把它仅视为旧query遗漏而假定可直接提取。原研究dsb/isotype方法由Controller核查转交，当前对象只证实CLR margin2且背景QC未记录，二者不能互相替代。

本轮实际主脚本exit0，见actual_execution_exit.json；现成值未变、无SSH/RDS/新提取/效应/评分。只提交覆盖与可行性，统筹者决定任何后续授权。
'''
 (R/'delivery_notes_zh.md').write_text(supplemental,encoding='utf-8')
 put('final_phase_status.json',{'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW','task':'HUMAN-REFERENCE18-ADT-COVERAGE-01','actual_main_exit':0,'RDS_reads':0,'SSH_calls':0,'new_value_extraction':0,'new_effects':0,'membership_changed':False,'STATUS_changed':False,'next_stage_authorized':False})
 required=['cell_coverage_trace.csv','full_source_panel_inventory.csv','priority_panel_audit.csv','existing_8cell_values_audit.csv','reference_availability_by_unit_state.csv','reference_barcode_index.csv','target_self_exclusion.csv','unit_summary.csv','public_panel_source_name_audit.csv','input_pre.json','input_post.json','QC.csv','summary.json','execution_log.json','executor_evidence_report_zh.md','delivery_notes_zh.md','delivery_readback_QC.json','actual_execution_exit.json','final_phase_status.json']
 put('required_artifact_manifest.json',[{'required_artifact':n,'path':n,'sha256':sha(R/n),'validation_basis':'Frozen source provenance/key checks in QC.csv and delivery_readback_QC.json; raw-value concordance; inventory-only limits in reports'} for n in required])
 files=[dict(path=p.relative_to(R).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(R.rglob('*')) if p.is_file()]
 put('output_manifest_v2.json',{'files':files,'self_excluded':True,'original_manifest_preserved':True,'closeout_script':str(Path(__file__).resolve()),'closeout_script_sha256':sha(Path(__file__).resolve())})
 print(json.dumps({'files':len(files),'required':len(required),'manifest_sha256':sha(R/'output_manifest_v2.json'),'report_sha256':sha(R/'executor_evidence_report_zh.md'),'status':'EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW'}))
