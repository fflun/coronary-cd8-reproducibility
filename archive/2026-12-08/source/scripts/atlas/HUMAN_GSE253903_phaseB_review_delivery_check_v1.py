"""Controller artifact delivery checks; no scientific recomputation."""
from pathlib import Path
import json,hashlib
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
O=ROOT/'results/HUMAN_GSE253903_CD8_ENTRY_STATE_01_v1/phase_b_controller_review_v1'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
coverage=json.loads((O/'coverage_record.json').read_text(encoding='utf-8'))
for u in coverage['units']:
    for cat in u['categories'].values():
        for c in cat['checks']: c['revision']=u['revision']
new=O/'coverage_record_validated.json'
assert not new.exists()
new.write_text(json.dumps(coverage,ensure_ascii=False,indent=2)+'\n',encoding='utf-8')
manifest=json.loads((O/'controller_output_manifest.json').read_text(encoding='utf-8'))
rows=[]
for a in manifest['artifacts']:
    p=ROOT/a['path']; rows.append(dict(path=a['path'],bytes_match=p.stat().st_size==a['bytes'],sha_match=sha(p)==a['sha256']))
assert all(x['bytes_match'] and x['sha_match'] for x in rows)
pd.DataFrame(rows).to_csv(O/'final_controller_delivery_check.csv',index=False)
print(json.dumps(dict(controller_artifacts_verified=len(rows),scientific_artifacts_changed=False)))
