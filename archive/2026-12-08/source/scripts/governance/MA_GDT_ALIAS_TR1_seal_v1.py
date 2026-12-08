import csv,json,hashlib,sys
from pathlib import Path
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def write(p,x):
 with p.open('x',encoding='utf-8') as f:json.dump(x,f,ensure_ascii=False,indent=2)
if sys.argv[1]=='remote':
 o=Path('/home/data/t130627/mouse_aorta_meta_atlas/google38_flash_a1/results/MA_GDT_ALIAS_TR1_v1/run02')
 files=list((o/'tables').glob('*.csv'))+[o/'execution.log',o/'sessionInfo.txt']
 write(o/'remote_output_manifest.json',dict(artifacts=[dict(relative_path=p.relative_to(o).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)]))
 print('REMOTE_OUTPUT_SEALED',len(files));sys.exit()
r=Path(__file__).resolve().parents[2];o=r/'results/MA_GDT_ALIAS_TR1_v1/run02'
remote=json.loads((o/'remote_output_manifest.json').read_text())
for e in remote['artifacts']:
 p=o/e['relative_path'];assert sha(p)==e['sha256'] and p.stat().st_size==e['bytes']
fr=json.loads((r/'results/tables/MA-GDT-ALIAS-TR1_task_freeze_v1.json').read_text())
for e in fr['inputs']:
 if not e['path'].startswith('/') and e['path']!='REMOTE_CD8':assert sha(r/e['path'])==e['sha256'],e['path']
# Sidecar-only official correction; no RDS or historical membership replacement.
files=[p for p in o.rglob('*') if p.is_file() and 'control' not in p.parts]
files += [r/'reports/MA-GDT-ALIAS-TR1_controller_adjudication_v1.md',r/'reports/tasks/MA-GDT-ALIAS-TR1_executor_task_v1.md',
 r/'reports/tasks/MA-GDT-ALIAS-TR1_run02_implementation_addendum.md',r/'scripts/atlas/MA_GDT_ALIAS_TR1_run02.R',
 r/'scripts/audit/MA_GDT_ALIAS_TR1_adjudication_v1.py',r/'results/tables/MA-GDT-ALIAS-TR1_task_freeze_v1.json',r/'results/tables/MA-GDT-ALIAS-TR1_run02_freeze.json']
entries=[dict(path=p.relative_to(r).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in sorted(files)]
dest=r/'results/tables/MA-GDT-ALIAS-TR1_reviewed_freeze_v1.json'
write(dest,dict(task='MA-GDT-ALIAS-TR1',verdict='TECHNICAL_PASS_CORRECTED_EVIDENCE_REVIEW_OVERLAY',
 original_CD8=1757,review_hold_within_CD8=95,old_joint=13,joint_review_hold=1,
 membership_or_RDS_overwritten=False,artifacts=entries))
task=r/'reports/tasks/MA-ID-ADT-EXPLORATORY-01_executor_task_v1.md'
deps=[dest,task,o/'tables/layer_membership_v1.csv',o/'tables/ADT_exploration_input_overlay.csv',
 r/'results/MA_S1_v1/run01/tables/thresholds_and_working_flags.csv',r/'results/MA_R2_v1/run01/tables/S1_flags_readonly.csv',
 r/'results/MA_L1_v1/run02/MA_L1_v1_barcode_crosswalk.csv',r/'results/tables/MA-L1_feature_inventory_v1.csv',
 r/'results/tables/MA-L1_input_manifest_v1.csv',r/'results/MA_U1_v1/run01/MA_U1_v1_source_mapping.csv',
 r/'results/tables/MA-U1_source_identifier_overlay_v1.csv',r/'results/MA_ID_ADT_01_v1/run01/remote_metadata_receipt.json']
write(r/'results/tables/MA-ID-ADT-EXPLORATORY-01_task_freeze_v1.json',dict(task='MA-ID-ADT-EXPLORATORY-01',
 status='DESIGN_FROZEN_NOT_EXECUTED',taskbook_sha256=sha(task),primary_exploratory_mapped=106,nested_joint=2,
 inference='DESCRIPTIVE_NO_CELL_P_NO_BOOTSTRAP_NO_IDENTITY_CERTIFICATION',inputs=[dict(path=p.relative_to(r).as_posix(),bytes=p.stat().st_size,sha256=sha(p)) for p in deps]))
print(json.dumps(dict(reviewed_sha256=sha(dest),ADT_task_sha256=sha(task),verified_remote_outputs=len(remote['artifacts']))))
