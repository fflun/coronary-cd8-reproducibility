"""Correct only an over-strict CSV float-text comparison; preserve v1 evidence."""
from pathlib import Path
import json, hashlib, datetime
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
v1=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_m2_review_v1.json'
out=ROOT/'results/tables/HUMAN-CD8-REFERENCE-MAP-01_controller_m2_review_v2.json'
assert not out.exists()
r=json.loads(v1.read_text(encoding='utf-8'))
assert [c['check'] for c in r['checks'] if not c['passed']]==['old_competing_interpretations_preserved']
# All already checked evidence remains identical; no need to repeat passing calculations.
assert all(sha(ROOT/p)==h for p,h in r['evidence_hashes'].items())
a=pd.read_csv(ROOT/'results/HUMAN_CD8_STATE_REFERENCE_01_v1/run01/tables/cluster_state_summary.csv',dtype=str,keep_default_na=False)
b=pd.read_csv(ROOT/'results/HUMAN_CD8_REFERENCE_MAP_01_v1/run01/tables/competing_interpretation_by_cluster.csv',dtype=str,keep_default_na=False)
numeric='largest_dataset_fraction'
assert len(a)==len(b)==11 and b.OOD_status.eq('NOT_CALIBRATED').all()
assert a.drop(columns=numeric).equals(b[a.columns].drop(columns=numeric))
errors=np.abs(a[numeric].astype(float)-b[numeric].astype(float))
assert errors.max()<=1e-15
for check in r['checks']:
    if check['check']=='old_competing_interpretations_preserved':
        check.update(passed=True,detail={'text_fields':'EXACT','numeric_field':numeric,'maximum_absolute_csv_roundtrip_difference':float(errors.max()),'roundtrip_tolerance':1e-15})
r.update(result='PASS',utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),parent_review=str(v1.relative_to(ROOT)),parent_review_sha256=sha(v1),correction='Controller v1 compared serialized numeric fraction as text. Two values differ only at IEEE/CSV roundtrip precision. No executor data, counts, membership, labels, parameters or thresholds changed; all other passing evidence hashes rechecked without scientific rerun.')
with out.open('x',encoding='utf-8') as f:json.dump(r,f,ensure_ascii=False,indent=2)
print(json.dumps({'result':r['result'],'checks':len(r['checks']),'max_float_roundtrip_difference':float(errors.max()),'output':str(out),'sha256':sha(out)},ensure_ascii=False))
