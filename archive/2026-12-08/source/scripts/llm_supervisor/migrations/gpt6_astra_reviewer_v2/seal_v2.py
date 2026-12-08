from pathlib import Path
import json,hashlib,datetime
OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
REPORT=ROOT/'reports/migrations/GPT6_ASTRA_REVIEWER_CANDIDATE_v2.md'
def rec(p):
 b=p.read_bytes();return {'path':p.relative_to(ROOT).as_posix(),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def js(p,x):
 with p.open('x',encoding='utf-8',newline='\n') as f:json.dump(x,f,ensure_ascii=False,indent=2);f.write('\n')
base=json.loads((OUT/'baseline.json').read_text(encoding='utf-8'))
last=json.loads((OUT/'evidence/final_integrity.json').read_text(encoding='utf-8'))
assert all(rec(ROOT/r['path'])==r for r in base['v1_preserved'])
assert all(rec(ROOT/r['path'])==r['after'] for r in last['source_control_sdk'])
manifest=OUT/'artifact_manifest.json';check=OUT/'manifest_check.json'
assert not manifest.exists() and not check.exists()
files=sorted(p for p in OUT.rglob('*') if p.is_file() and p not in [manifest,check])+[REPORT]
rows=[rec(p) for p in files]
assert len(set(r['path'] for r in rows))==len(rows)
js(manifest,{'schema_version':2,'status':'V2_CANDIDATE_ONLY_NOT_APPLIED','base_path':str(ROOT),
 'excludes':['artifact_manifest.json','manifest_check.json'],
 'exclusion_reason':'Avoid recursive self-hash; manifest_check binds manifest SHA256.',
 'artifacts':rows})
loaded=json.loads(manifest.read_text(encoding='utf-8'))
assert all(rec(ROOT/r['path'])==r for r in loaded['artifacts'])
js(check,{'checked_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'manifest_sha256':rec(manifest)['sha256'],'artifact_count':len(rows),'verified_count':len(rows),'mismatches':[],
 'v1_preserved_count':len(base['v1_preserved']), 'status':'PASS',
 'live_model_calls':0,'production_entry_adopted':False,'actual_astra_invocation_verified':False})
print(json.dumps({'artifacts':len(rows),'manifest_check':'PASS','v1_preserved':len(base['v1_preserved'])}))
