from pathlib import Path
import json,hashlib,difflib,datetime
OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
E=OUT/'evidence'
def rec(p):
 b=p.read_bytes();return {'path':p.relative_to(ROOT).as_posix(),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def save(p,s):
 with p.open('x',encoding='utf-8',newline='\n') as f:f.write(s)
def js(p,x):save(p,json.dumps(x,ensure_ascii=False,indent=2)+'\n')
base=json.loads((OUT/'baseline.json').read_text(encoding='utf-8'))
verification=json.loads((E/'offline_verification.json').read_text(encoding='utf-8'))
assert all(c['passed'] for c in verification['checks'])
assert all(c['text_equal'] for c in verification['patch_reconstruction'])
v1_drift=[r['path'] for r in base['v1_preserved'] if rec(ROOT/r['path'])!=r]
assert not v1_drift
rows=[{'path':r['path'],'before':r,'after':rec(ROOT/r['path']),'unchanged':r==rec(ROOT/r['path'])} for r in base['source_control_sdk']]
drift=[r['path'] for r in rows if not r['unchanged']]
assert all(p=='STATUS.md' for p in drift),drift
old=(OUT/'baseline/STATUS.md').read_bytes().splitlines(keepends=True)
new=(ROOT/'STATUS.md').read_bytes().splitlines(keepends=True)
ops=difflib.SequenceMatcher(None,old,new,autojunk=False).get_opcodes()
assert all(op[0] in ['equal','insert'] for op in ops), 'STATUS has changes beyond append/insertion; requires review'
diff=''.join(difflib.unified_diff([s.decode('utf-8') for s in old],[s.decode('utf-8') for s in new],fromfile='baseline/STATUS.md',tofile='observed/STATUS.md'))
save(E/'observed_status_administrative_addition.patch',diff)
js(E/'baseline_drift_review.json',{
 'changed_paths':drift,'status_old_bytes_preserved':True,
 'classification':'OBSERVED_STATUS_ADMINISTRATIVE_ADDITION_OUTSIDE_REVIEWER_BRANCH',
 'basis':'Byte-line diff contains only insertions; reviewer source, SDK and v1 evidence unchanged. No scientific interpretation or Controller authorship independently audited.',
 'handling':'Do not rewrite baseline, root STATUS, Executor or scientific artifacts; preserve original OFFLINE_REVIEW_REQUIRED receipt. Isolated synthetic reviewer smoke does not depend on this Human status.',
 'smoke_impact':'No blocker for isolated synthetic reviewer-only smoke; not a blanket waiver for production adoption',
 'details':rows})
result={
 'checked_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'status':'V2_OFFLINE_PASS_WITH_DISCLOSED_STATUS_ADDITION',
 'P1':'FIXED_OFFLINE_REAL_SDK_INITIALIZATION', 'P2':'POSITIVE_AND_NEGATIVE_ACCEPTANCE_ORACLE_VALIDATED_OFFLINE',
 'baseline_tests':{'passed':4,'total':4},'candidate_tests':{'passed':19,'total':19},'acceptance_oracle_tests':{'passed':5,'total':5},
 'source_control_sdk_checked':len(rows),'unchanged_count':sum(r['unchanged'] for r in rows),'observed_drift':drift,
 'v1_checked':len(base['v1_preserved']),'v1_drift':v1_drift,
 'requested_model':'gpt-6-astra','requested_reasoning_effort':'xhigh',
 'candidate_compatible_with_astra':'OFFLINE_SDK_INITIALIZATION_AND_CONFIG_ONLY',
 'actual_astra_invocation_verified':False,'observed_model':None,
 'single_smoke_code_prerequisites_met':True,'single_smoke_authorized_now':False,
 'remaining_code_blockers':[],
 'unverified':['actual model availability/identity','CLI inference compatibility','runtime sandbox/MCP enforcement','Astra semantic judgment'],
 'next_stage_limits':'One separately authorized reviewer-only synthetic smoke after confirming isolation/config; no DeepSeek main entry, no scientific data, no retry or adoption.',
 'production_entry_adopted':False,'existing_executor_modified':False,
 'live_model_calls':0,'server_connections':0,'rds_reads':0,'science_runs':0}
js(E/'final_offline_verification.json',result)
js(E/'final_integrity.json',{'source_control_sdk':rows,'v1_drift':v1_drift,'v1_checked':len(base['v1_preserved'])})
print(json.dumps({'status':result['status'],'unchanged':result['unchanged_count'],'total':len(rows),'v1_preserved':result['v1_checked']},ensure_ascii=False))
