from pathlib import Path
import json,hashlib,subprocess,difflib,shutil,datetime
OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
V1=ROOT/'scripts/migrations/gpt6_astra_reviewer_v1'
E=OUT/'evidence';E.mkdir(exist_ok=True)
def save(p,s):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8',newline='\n') as f:f.write(s)
def js(p,x):save(p,json.dumps(x,ensure_ascii=False,indent=2)+'\n')
def rec(p):
 b=p.read_bytes();return {'path':p.relative_to(ROOT).as_posix(),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
checks=[]
def run(name,args,expected=0):
 r=subprocess.run(list(map(str,args)),cwd=ROOT,capture_output=True,text=True,encoding='utf-8',errors='replace',timeout=55,creationflags=subprocess.CREATE_NO_WINDOW)
 save(E/(name+'.log'),r.stdout+r.stderr)
 row={'name':name,'argv':list(map(str,args)),'expected_exit':expected,'exit_code':r.returncode,'passed':r.returncode==expected}
 checks.append(row);print(json.dumps(row,ensure_ascii=False))
 return r
node=shutil.which('node')
# Preserve reproducible evidence of v1 P1 without constructing any client.
run('v1_p1_esm_failure',[node,'--input-type=module','-e',
 'import {createRequire} from "node:module";const r=createRequire(process.argv[1]);try{r.resolve("@openai/codex-sdk");process.exitCode=2;}catch(e){console.log(JSON.stringify({code:e.code,message:e.message}));process.exitCode=e.code==="ERR_PACKAGE_PATH_NOT_EXPORTED"?1:3;}',
 (ROOT/'scripts/llm_supervisor/supervisor.mjs').as_uri()],expected=1)
run('baseline_tests',[node,'--test',OUT/'baseline/scripts/llm_supervisor/supervisor.test.mjs'])
run('candidate_tests',[node,'--test',OUT/'candidate/scripts/llm_supervisor/supervisor.test.mjs'])
run('acceptance_oracle_tests',[node,'--test',OUT/'acceptance_oracle.test.mjs'])
run('real_sdk_initialization',[node,OUT/'real_sdk_init_check.mjs'])
for name in ['supervisor.mjs','reviewer-runtime.mjs']:
 run('syntax_'+name,[node,'--check',OUT/'candidate/scripts/llm_supervisor'/name])

names=['README.md','supervisor.mjs','supervisor.test.mjs','reviewer-runtime.mjs']
def patch_between(base):
 lines=[]
 for name in names:
  rel='scripts/llm_supervisor/'+name
  p=base/rel;a=p.read_text(encoding='utf-8').splitlines(keepends=True) if p.exists() else []
  b=(OUT/'candidate'/rel).read_text(encoding='utf-8').splitlines(keepends=True)
  lines.extend(difflib.unified_diff(a,b,fromfile='a/'+rel if p.exists() else '/dev/null',tofile='b/'+rel))
 return ''.join(lines)
save(OUT/'candidate_v2.patch',patch_between(OUT/'baseline'))
save(OUT/'v1_to_v2.patch',patch_between(V1/'candidate'))
rebuild=[]
for label,base,patch in [('baseline',OUT/'baseline','candidate_v2.patch'),('v1',V1/'candidate','v1_to_v2.patch')]:
 scratch=OUT/('patch_check_'+label)
 for p in (base/'scripts/llm_supervisor').iterdir():
  if p.is_file():
   target=scratch/'scripts/llm_supervisor'/p.name;target.parent.mkdir(parents=True,exist_ok=True)
   with target.open('xb') as f:f.write(p.read_bytes())
 prefix='--directory='+scratch.relative_to(ROOT).as_posix()
 r=run(label+'_patch_check',['git','apply','--check',prefix,OUT/patch])
 if r.returncode==0:run(label+'_patch_rebuild',['git','apply',prefix,OUT/patch])
 for name in names:
  a=scratch/'scripts/llm_supervisor'/name;b=OUT/'candidate/scripts/llm_supervisor'/name
  rebuild.append({'base':label,'file':name,'text_equal':a.exists() and a.read_text(encoding='utf-8')==b.read_text(encoding='utf-8')})
baseline=json.loads((OUT/'baseline.json').read_text(encoding='utf-8'))
drift=[r['path'] for r in baseline['source_control_sdk'] if rec(ROOT/r['path'])!=r]
v1drift=[r['path'] for r in baseline['v1_preserved'] if rec(ROOT/r['path'])!=r]
result={'checked_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),
 'status':'OFFLINE_PASS' if all(c['passed'] for c in checks) and all(r['text_equal'] for r in rebuild) and not drift and not v1drift else 'OFFLINE_REVIEW_REQUIRED',
 'checks':checks,'patch_reconstruction':rebuild,
 'source_control_sdk_checked':len(baseline['source_control_sdk']),'source_control_sdk_drift':drift,
 'v1_items_checked':len(baseline['v1_preserved']),'v1_drift':v1drift,
 'requested_model':'gpt-6-astra','requested_reasoning_effort':'xhigh',
 'candidate_compatible_with_astra':'OFFLINE_INITIALIZATION_ONLY',
 'actual_astra_invocation_verified':False,'observed_model':None,
 'model_behavior_evaluation':'NOT_RUN','runtime_sandbox_and_mcp_enforcement':'UNVERIFIED',
 'live_model_calls':0,'science_runs':0,'server_connections':0,'rds_reads':0,
 'production_entry_adopted':False,'existing_executor_modified':False}
js(E/'offline_verification.json',result)
print(json.dumps({'status':result['status'],'checks':len(checks),'drift':drift,'v1_drift':v1drift},ensure_ascii=False))
