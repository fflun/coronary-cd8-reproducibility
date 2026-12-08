"""Controller-authorized packaging only. No scientific task reruns, SSH or RDS reads."""
import sys,csv,json,hashlib,datetime,subprocess,os
from pathlib import Path
ROOT=Path(__file__).resolve().parents[2];RUN=ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01';REC=RUN/'logs/packaging_recovery01'
def now():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def save(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,indent=2,ensure_ascii=False)
def file_row(p):
 row=dict(path=str(p),bytes=p.stat().st_size,sha256=sha(p))
 if p.suffix=='.csv':
  with p.open(encoding='utf-8-sig',newline='') as f:
   reader=csv.reader(f);header=next(reader);n=0
   for r in reader:
    assert len(r)==len(header),f'CSV column mismatch {p.name}'
    n+=1
  row.update(rows=n,columns=len(header))
 return row
def files():
 return sorted(set(p for p in list(RUN.rglob('*'))+list((ROOT/'scripts/atlas').glob('HUMAN_CD8_STATE_REFERENCE_01*.py'))+list((ROOT/'scripts/atlas').glob('HUMAN_CD8_STATE_REFERENCE_01*.R')) if p.is_file() and p.name not in ['output_manifest.json','terminal_verification.json']))
csv.field_size_limit(16*1024*1024)
if len(sys.argv)>1 and sys.argv[1]=='inventory_worker':
 rows=[file_row(p) for p in files() if p not in [REC/'worker.stdout.log',REC/'worker.stderr.log']]
 save(REC/'checked_inventory.json',dict(utc=now(),artifacts=rows,parser_field_limit=csv.field_size_limit()))
 print('Existing artifacts inventory verified; no analysis rerun')
else:
 REC.mkdir(exist_ok=False)
 auth=ROOT/'reports/HUMAN-CD8-STATE-REFERENCE-01_packaging_recovery_authorization_v1.md'
 save(REC/'authorization_observation.json',dict(path=str(auth),sha256=sha(auth),bytes=auth.stat().st_size,observed_at=now(),not_backdated=True))
 before={str(p):sha(p) for p in RUN.rglob('*') if p.is_file()}
 with (REC/'worker.stdout.log').open('xb') as so,(REC/'worker.stderr.log').open('xb') as se:
  p=subprocess.Popen([sys.executable,'-X','utf8',str(Path(__file__).resolve()),'inventory_worker'],stdout=so,stderr=se)
  start=now();exit_code=p.wait()
 save(REC/'actual_child_exit.json',dict(pid=p.pid,start=start,end=now(),exit=exit_code,observed_by_parent_pid=os.getpid(),scope='CSV inventory verification only'))
 assert exit_code==0,'Packaging worker failed; STOP, no additional repair'
 for name,h in before.items():assert sha(Path(name))==h,'Existing artifact changed during packaging: '+name
 supersession='''# 封包恢复完成及权威终态

原seal.py真实exit1（CSV默认字段长度上限），旧final_phase_status.json与logs/final_execution_receipt.json均保留；旧预写COMPLETE不能单独作为退出或交付证明。

本次依Controller仅封包授权，提高CSV清单parser上限为16MiB，独立子进程只核已有文件hash/bytes/CSV行列并真实exit0。全部A/B表、报告与原输入不变。无SSH、RDS读取或分析重跑。

权威终态：final_phase_status_v2.json；权威清单：output_manifest.json；实际退出：logs/packaging_recovery01/actual_child_exit.json。terminal_verification.json在manifest后独立验证其hash/覆盖，是唯一为避免循环hash而不被manifest列入的终态记录（manifest自身也不递归列自身）。现有早期receipt/status保留历史且不替代v2。

权威数值表：cluster_literature_evidence_v2.csv及reference_feature_coverage_v2.csv；原v1保留但HVG旧coverage错误不用于结论。中文报告/执行报告在第一次seal前写出，完成状态现在由v2与实际exit/manifest共同支持。

EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW。执行者已停止；不自动进入mapping或身份升级。
'''
 with (RUN/'封包恢复说明.md').open('x',encoding='utf-8') as f:f.write(supersession)
 save(RUN/'final_phase_status_v2.json',dict(task='HUMAN-CD8-STATE-REFERENCE-01',status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',supersedes='final_phase_status.json prewritten before seal exit1; preserved',parent_observed_child_exit=exit_code,A='COMPLETE',B='BODY_AUDIT_COMPLETE_WITH_DOCUMENTED_LIMITATIONS',project_RDS_reads=0,reference_RDS_reads_total=1,recovery_RDS_reads=0,recovery_SSH=0,analysis_rerun=False,identity_upgraded=False,stop=True,utc=now()))
 rows=[file_row(p) for p in files()]
 required=['tables/cluster_literature_evidence_v2.csv','tables/cluster_state_summary.csv','tables/paper_definition_evidence.csv','tables/canonical_vs_hvg_evidence_ledger.csv','tables/reference_source_manifest.csv','tables/reference_label_source_coverage.csv','tables/reference_training_provenance.csv','tables/reference_project_overlap.csv','tables/reference_feature_coverage_v2.csv','tables/reference_state_blindspots.csv','tables/backup_reference_suitability.csv','tables/reference_suitability_decision.csv','executor_evidence.md','中文综合报告.md','future_mapping_plan_DRAFT.md','input_pre.json','input_post.json','tables/QC.csv','semantic_manifest.csv','final_phase_status_v2.json','封包恢复说明.md','logs/packaging_recovery01/actual_child_exit.json']
 paths={x['path'] for x in rows};assert all(str(RUN/p) in paths for p in required)
 save(RUN/'output_manifest.json',dict(utc=now(),artifacts=rows,required_artifacts=required,required_coverage_complete=True,exceptions=['output_manifest.json self','terminal_verification.json post-manifest verification to avoid circular hash'],reference_input='External reference RDS is input not output; exact file/hash receipts in sources/local_download_attempt1.json and transport03/snapshot/reference_pre.json',supersession='final_phase_status_v2.json and 封包恢复说明.md are authoritative packaging status; earlier status/exit retained'))
 for r in rows:assert Path(r['path']).stat().st_size==r['bytes'] and sha(Path(r['path']))==r['sha256']
 save(RUN/'terminal_verification.json',dict(utc=now(),manifest_sha256=sha(RUN/'output_manifest.json'),artifact_count=len(rows),all_artifact_hashes_reverified=True,required_artifacts_covered=len(required),child_exit=exit_code,existing_artifacts_preserved=len(before),status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',stop=True,independent_record_excluded_from_manifest_to_avoid_cycle=True))
 print(json.dumps(dict(status='EXECUTION COMPLETE / AWAITING CONTROLLER REVIEW',artifact_count=len(rows),manifest_sha256=sha(RUN/'output_manifest.json'),terminal_sha256=sha(RUN/'terminal_verification.json'),child_exit=exit_code)))
