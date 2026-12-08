"""Preserve failed M0 and freeze a bounded interface-only recovery authorization."""
from pathlib import Path
import hashlib,json,csv
from datetime import datetime,timezone
R=Path(__file__).resolve().parents[2]
OUT=R/'results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_M0_recovery01_freeze_v1.json'
assert not OUT.exists()
def rec(p):
 p=Path(p);p=p if p.is_absolute() else R/p
 assert p.suffix.lower()!='.rds'
 b=p.read_bytes();return dict(path=str(p),relative_path=p.relative_to(R).as_posix(),bytes=len(b),sha256=hashlib.sha256(b).hexdigest())
fp='results/tables/HUMAN-TPEX-CLUSTER-REVIEW-01_input_freeze_v1.json'
freeze=json.loads((R/fp).read_text(encoding='utf-8-sig'))
for a in freeze['inputs']:
 n=rec(a['path']); assert n['sha256']==a['sha256'] and n['bytes']==a['bytes'],a['path']
mp='results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/manifest.json'
m=json.loads((R/mp).read_text(encoding='utf-8-sig'))
for a in m['artifacts']:
 n=rec(a['path']);assert n['sha256']==a['sha256'] and n['bytes']==a['bytes'],a['path']
def rows(p):
 with (R/p).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
base='results/HUMAN_SCRUBLET_RESTORE_01_v1/run02/tables/'
meta=rows(base+'reviewed_metadata_repaired.csv');role={r['barcode']:r for r in rows(base+'reference_role_repaired.csv')}
unknown={'','NA','UNKNOWN'}
known=[r for r in meta if r['working_unit_id'] not in unknown]
assert all(r['working_unit_id']==role[r['barcode']]['unit_id'] for r in known)
assert len(meta)-len(known)==2611
auth=rec('reports/tasks/HUMAN-TPEX-CLUSTER-REVIEW-01_M0_recovery01_authorization_v1.md')
result=dict(task='HUMAN-TPEX-CLUSTER-REVIEW-01',status='BOUNDED M0 INTERFACE RECOVERY AUTHORIZED',utc=datetime.now(timezone.utc).isoformat(),authorization=auth,original_input_freeze=rec(fp),original_input_count_unchanged=len(freeze['inputs']),parent_manifest=rec(mp),parent_artifacts=[rec(a['path']) for a in m['artifacts']],known_working_unit_conflicts=0,unknown_working_unit_cells=2611,new_run_relative='results/HUMAN_TPEX_CLUSTER_REVIEW_01_v1/run01/recovery01',scientific_rules_changed=False,RDS_reads=0,STATUS_modified=False,controller_note=rec('reports/HUMAN-TPEX-CLUSTER-REVIEW-01_M0_controller_interface_note_v1.md'),script=rec(__file__))
with OUT.open('x',encoding='utf-8',newline='\n') as f:json.dump(result,f,ensure_ascii=False,indent=2);f.write('\n')
print(json.dumps(dict(freeze=rec(OUT),authorization=auth,inputs_unchanged=51,parent_artifacts_verified=len(m['artifacts'])),ensure_ascii=False))
