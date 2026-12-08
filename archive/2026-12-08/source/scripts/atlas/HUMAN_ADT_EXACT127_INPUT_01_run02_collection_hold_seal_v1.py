"""Local-only recovery failure preservation and manifest."""
import sys,json
from pathlib import Path
sys.dont_write_bytecode=True
import HUMAN_ADT_EXACT127_INPUT_01_run02_transport_v1 as t
pre=json.loads((t.OUT/'logs/collection_recovery_preservation_pre_v1.json').read_text())
for a in pre['preserved_records']:assert t.fp(a['path'])==a
assert t.fp(pre['old_hold_manifest']['path'])==pre['old_hold_manifest']
for a in json.loads((t.OUT/'inputs/input_pre.json').read_text()):assert t.fp(a['path'])==a
files=[t.OUT/'logs'/n for n in ['collection_recovery_preservation_pre_v1.json','collection_recovery_status01.stdout','collection_recovery_status01.stderr','collection_recovery_status01_receipt.json']]
files += [Path('reports/HUMAN-ADT-EXACT127-INPUT-01_run02_collection_hold_v1.md'),Path('scripts/atlas/HUMAN_ADT_EXACT127_INPUT_01_run02_recover_collect_v1.py'),Path(__file__).relative_to(t.ROOT),Path('reports/tasks/HUMAN-ADT-EXACT127-INPUT-01_run02_collection_recovery_v1.md')]
records=[t.fp(p) for p in files]
t.save(t.OUT/'logs/collection_recovery_hold_manifest_v1.json',dict(status='HOLD / TRANSPORT_CONNECTION_UNAVAILABLE',old31_preserved=True,old55_preserved=True,attempts=1,elapsed_since_status02=pre['status02_elapsed_seconds'],collect_attempts=0,readRDS_calls=0,launch_calls=0,required_artifacts=records))
assert all(t.fp(a['path'])==a for a in records)
print('Recovery HOLD sealed;',len(records),'records; old31 and55 unchanged; collect=0.')
