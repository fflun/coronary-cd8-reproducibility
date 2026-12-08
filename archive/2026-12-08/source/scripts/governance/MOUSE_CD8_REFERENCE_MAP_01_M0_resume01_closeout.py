"""Local-only environment RETURN evidence. Never reconnect or rerun R."""
from MOUSE_CD8_REFERENCE_MAP_01_M0_transport import ROOT,RUN,inputs,save,sha
import json,csv,datetime
D=RUN/'resume01';rows=inputs('resume01_post')
assert rows==json.loads((RUN/'input/local_resume01_pre.json').read_text())
with (D/'input_pre_post.csv').open('x',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
state={'status':'RETURN / ENVIRONMENT IMPLEMENTATION CONFLICT','connection':'retry succeeded; remote command exit0','R_exit':1,'R_pid':3365738,'supervisor_pid':3365737,'version_gate':'literal 1.7-4 versus packageVersion string 1.7.4','package_load_count':11,'matching_literal_version_count':10,'environment_PASS':False,'toy':'NOT_EXECUTED','reference_reads':0,'query_reads':0,'reference_acquisition':'NOT_EXECUTED','query_hash':'NOT_EXECUTED','mapping':'NOT_EXECUTED','inputs_unchanged':36,'next':'Controller version-gate/fixture implementation correction authorization; no package upgrade, no scientific change'}
save(D/'progress_return.json',state)
report='''# MOUSE-CD8-REFERENCE-MAP-01 M0 resume01 executor RETURN

## Execution status
RETURN / ENVIRONMENT IMPLEMENTATION CONFLICT / AWAITING CONTROLLER REVIEW

## Actual execution
User explicitly authorized recovery after network restoration. Prior STOP, output_manifest_M0.json and all failed-attempt records remain unchanged. Read active progress and current STATUS; original 36 frozen local inputs match before/after resume01.

2026-09-12 01:47:53 UTC: first connection rejected with Exceeded MaxStartups. After 10-second backoff, the sole retry at 01:48:03 UTC succeeded, host/uid guard passed, remote run did not exist and related-process guard passed. Environment script actually ran once. Supervisor PID3365737; R PID3365738; R exit1, SSH exit0. Runtime 11.38s, maximum RSS731216KiB, CPU124% (time output), within CPU4/memory16GiB budget. OMP/OpenBLAS/MKL requested1. No package installed or changed.

## Verified results
R4.5.3 gate passed. All11 named namespaces loaded. Ten version strings exactly matched. Matrix reported `1.7.4` from `as.character(packageVersion('Matrix'))` while frozen text is `1.7-4`, causing `all(tab$actual == tab$expected)` to stop before source/formals/toy/reference work. Actual package paths and versions are in preflight/package_versions.csv. This alone does not demonstrate installed-package drift. Raw DESCRIPTION version was not captured, so exact DESCRIPTION verification remains pending.

An existing accepted engineering implementation already addresses this representation distinction: scripts/atlas/HUMAN_CD8_REFERENCE_MAP_01_env_ir2_resume01_version01_audit.R defines version_ok as exact DESCRIPTION equality plus compareVersion(actual_numeric,locked)==0, with positive and true-change negative fixtures. The new M0 script failed to reuse this semantic version check. This is an executor implementation gap, not grounds to install another Matrix or change the frozen version.

## Full-chain requirements — implementation — gap — impact — minimum revision
|Requirement|Implementation/evidence|Gap and impact|Minimum proposed correction (NOT EXECUTED)|
|---|---|---|---|
|Fixed contract and inputs|Full task/v2/resume read;36 pre/post hashes match|None locally|Preserve original freeze and STATUS|
|Bounded unique SSH and run/PID guard|First255, retry0;guard passed;actual R PID/exit|Connectivity recovered; no further connection needed to diagnose|Do not repeat successful connection as scientific work|
|Reuse pinned package environment|11 namespaces loaded;literal string comparison|Hyphen/dot representation rejected; DESCRIPTION not captured|Reuse exact DESCRIPTION+compareVersion gate and accepted positive/negative fixtures; no upgrade|
|Actual session/source/body/formals|Code comes after failing assertion|NOT_EXECUTED; no environment PASS|Capture package/session facts before aggregate assertions in independent corrected receipt|
|General/tie/low/small toy and capture|Prepared only, none executed|No equality/RNG/support claims valid|Review deterministic tie coverage and source-order assertions before authorized run; preserve algorithm|
|Serializer NA/0/Unicode/longfield|Uses identical(x,y) after read.csv inference|Static concern: inferred integer vs numeric can reject equivalent values; not an observed test failure|Use explicit frozen schema types or value+type contract tests; include negative controls, no NA/zero conflation|
|Reference bytes/MD5/SHA and one schema read|Not reached|NOT_EXECUTED|Only after actual corrected env/toy PASS|
|Query file hash, no query RDS read|Not reached; no RDS call executed|File integrity pending|Stream hash only in M0|
|Complete M0 package|This is an immutable RETURN supplement|Successful M0 evidence still missing|Review correction scope before execution; no mapping|

This is not a source, orthology, reference-contract or biological failure. No marker/member/parameter/frozen result changed. No automated patch-and-rerun was attempted after R exit1. No source query/reference RDS read, download, mapping or M1–M4/C1 occurred. 36 local frozen hashes including STATUS are unchanged. Sidecar grain audit and all later M0 steps remain pending, not failed or falsely passed.

## Outputs and next action
Resume supplement: results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/resume01/output_manifest_return.json. It indexes connection logs, actual remote environment script, package-version table, environment error, stdout/stderr/resource log, PID/start/exit and this report. The prior output_manifest_M0.json is retained as historical connection-RETURN evidence and is not the index of this new supplement.

Suggested next instruction: Authorize a minimal M0 engineering correction using exact DESCRIPTION plus semantic version equality and schema-aware fixtures, preserve all failed evidence, validate the corrected preflight before reference access; no frozen method/version change or mapping authorization.
'''
p=D/'M0_resume01_executor_evidence.md';p.write_text(report,encoding='utf-8')
save(D/'local_closeout_receipt.json',{'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'local_only':True,'inputs_pre_post_unchanged':True,'network_calls':0})
files=[]
for p in sorted(RUN.rglob('*')):
 if p.is_file() and p.name!='output_manifest_return.json':files.append({'path':str(p.relative_to(RUN)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
scripts=[]
for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0*')):
 if p.is_file():scripts.append({'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
save(D/'output_manifest_return.json',{'status':state,'self_excluded':True,'files':files,'scripts':scripts,'prior_manifest_preserved':True})
print(json.dumps({'status':state['status'],'files':len(files),'manifest_sha256':sha(D/'output_manifest_return.json')}))
