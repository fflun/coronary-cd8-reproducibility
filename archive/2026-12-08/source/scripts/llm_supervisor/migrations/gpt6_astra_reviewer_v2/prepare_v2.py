from pathlib import Path
import json,hashlib,datetime

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[3]
V1=ROOT/'scripts/migrations/gpt6_astra_reviewer_v1'
def rec(p):
 b=p.read_bytes(); return {'path':p.relative_to(ROOT).as_posix(),'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()}
def save(p,s):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('x',encoding='utf-8',newline='\n') as f:f.write(s)
def js(p,x):save(p,json.dumps(x,ensure_ascii=False,indent=2)+'\n')
assert not (OUT/'baseline.json').exists()
old=json.loads((V1/'artifact_manifest.json').read_text(encoding='utf-8'))
assert all(rec(ROOT/r['path'])==r for r in old['artifacts'])
base=json.loads((V1/'baseline.json').read_text(encoding='utf-8'))
inputs=[rec(ROOT/r['path']) for r in base['files']+base['sdk_files']]
assert all(a['sha256']==b['sha256'] for a,b in zip(inputs,base['files']+base['sdk_files']))
preserved=[rec(p) for p in V1.rglob('*') if p.is_file()]
preserved.append(rec(ROOT/'reports/migrations/GPT6_ASTRA_REVIEWER_CANDIDATE_v1.md'))
js(OUT/'baseline.json',{'created_at':datetime.datetime.now(datetime.timezone.utc).isoformat(),'source_control_sdk':inputs,'v1_preserved':preserved,'v1_manifest_verified':True})
for r in inputs:
 p=ROOT/r['path']; target=OUT/'baseline'/r['path'];target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(p.read_bytes())
for name in ['supervisor.mjs','supervisor.test.mjs','README.md','package.json']:
 p=V1/'candidate/scripts/llm_supervisor'/name
 target=OUT/'candidate/scripts/llm_supervisor'/name
 target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(p.read_bytes())
source=(OUT/'candidate/scripts/llm_supervisor/supervisor.mjs').read_text(encoding='utf-8')
source=source.replace('import { createRequire } from "node:module";', 'import { prepareReviewer, persistReviewerFailure, sanitizedError } from "./reviewer-runtime.mjs";')
start=source.index('async function findCodexCliOverride()')
end=source.index('// The injected runtime',start)
source=source[:start]+source[end:]
start=source.index('  const runtime = injectedRuntime ?? await loadReviewRuntime();')
end=source.index('  const relativeTask',start)
source=source[:start]+'''  const prepared = await prepareReviewer({ runDir, workingDirectory: projectRoot,
    taskPath, candidatePaths }, injectedRuntime ? {
      resolveSdk: () => "file:///offline-sdk/dist/index.js",
      readMetadata: async () => ({ version: injectedRuntime.sdkVersion ?? null }),
      importSdk: async () => ({ Codex: injectedRuntime.Codex }),
      findCli: async () => ({ path: injectedRuntime.codexPathOverride ?? null,
        version: injectedRuntime.cliVersion ?? null }),
    } : undefined);
  const { thread, request, requestPath } = prepared;
''' + source[end:]
start=source.index('  const requestPath = path.join(runDir, "codex-review-request.json");',source.index('export async function runCodexReview'))
end=source.index('  const startedAt = Date.now();',start)
source=source[:start]+source[end:]
start=source.index('    // Keep failure provenance')
end=source.index('\n  }\n}',start)
source=source[:start]+'''    await persistReviewerFailure(runDir, request, "REVIEW_EXECUTION", error, thread.id ?? null);
    throw sanitizedError(error);
''' + source[end:]
# Allow a future explicitly scoped reviewer-only smoke to use a synthetic directory.
source=source.replace('export async function runCodexReview({ runDir, taskPath, candidatePaths },',
 'export async function runCodexReview({ runDir, taskPath, candidatePaths, workingDirectory = projectRoot },')
source=source.replace('await prepareReviewer({ runDir, workingDirectory: projectRoot,','await prepareReviewer({ runDir, workingDirectory,')
(OUT/'candidate/scripts/llm_supervisor/supervisor.mjs').write_text(source,encoding='utf-8',newline='\n')
print(str(OUT))
