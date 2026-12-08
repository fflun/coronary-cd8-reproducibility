"""Corrective local failure addendum; no tests/network/RDS rerun or old overwrite."""
from pathlib import Path
import json,datetime
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core import *
ROOT=Path(__file__).resolve().parents[2];D=ROOT/'results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/m0_ir1_v2_local'
before=json.loads((D/'input_pre.json').read_text());verify_rows(ROOT,before)
freeze=json.loads((D/'script_freeze_pre.json').read_text());verify_rows(ROOT,freeze['scripts'])
save(D/'input_post_failure.json',{'rows':before,'all_unchanged':True,'time':datetime.datetime.now(datetime.timezone.utc).isoformat()})
save(D/'script_freeze_post_failure.json',{'scripts':freeze['scripts'],'all_unchanged':True,'note':'Original tested scripts unchanged; this closeout-only script separately indexed.'})
tests=json.loads((D/'test_summary.json').read_text());assert tests['tests']==34 and tests['status']=='PASS'
py=json.loads((D/'logs/python_tests_exit.json').read_text());r=json.loads((D/'logs/R_syntax_synthetic_exit.json').read_text());parent=json.loads((D/'logs/local_exit.json').read_text())
rows=[
 ('authorization/input','frozen hashes, original+IR1+local-chain+old RETURN artifacts','PASS','input_pre.json; input_post_failure.json','none'),
 ('explicit sidecar scope','9-table explicit path/key/range contract and exactID tests','PASS_LOCAL','sidecar_scope.csv; local_tests.csv','no remote query object inspection'),
 ('transport lifecycle','START once, inspect after uncertainty,30s mocked backoff,STOP','PASS_MOCK','mock_transport/; local_tests.csv','actual transport NOT_EXECUTED'),
 ('full pipeline','source/env/reference/schema/queryhash/report dependency simulation','PASS_MOCK','complete_pipeline_fixture/; local_tests.csv','actual remote stages NOT_EXECUTED'),
 ('required artifact collection','missing/large/uncollected/hash/nonzero-exit negative checks','PASS_MOCK','local_tests.csv','actual M0 evidence NOT_EXECUTED'),
 ('Python syntax','AST parse of all prepared Python sources','PASS_LOCAL','syntax_python.csv','none for Python syntax'),
 ('R syntax/serializer/version','local R4.6.1 invocation attempted','FAILED_BEFORE_SCRIPT_READ','logs/R_syntax_synthetic_stderr.log','Windows Chinese command-argument/path encoding; no R syntax/fixture completion'),
 ('producer consumer table','stage contracts and full code prepared','PREPARED_NOT_FULLY_VALIDATED','stage_contract.json; prepared scripts','R parsing and final bundle execution pending'),
 ('script freeze/prepost','original tested script hashes retained','PASS_LOCAL_INTEGRITY','script_freeze_pre.json; script_freeze_post_failure.json','new closeout script separately indexed'),
 ('terminal','local-only scope retained;remote stayspaused','RETURN','LOCAL_CHAIN_executor_evidence_failure_addendum.md','Controller scoped local path/encoding recovery decision')]
table(D/'requirements_implementation_evidence_gap.csv',[dict(zip(['requirement','implementation','status','evidence','gap'],r)) for r in rows])
report=f'''# LOCAL CHAIN failure addendum — authoritative correction

## Status
RETURN / LOCAL R SCRIPT PATH ENCODING FAILURE

This addendum supersedes completion claims in the automatically generated LOCAL_CHAIN_executor_evidence.md. That earlier report is retained unchanged with its index for audit. Its statement that local R parsed prepared code and ran base-R fixtures is NOT supported and is withdrawn. Its input pre/post statement was not yet backed by a post receipt at generation; the separate post-failure check now verifies all original inputs and tested scripts unchanged.

## Actual results
Python child PID{py['pid']},exit{py['exit_code']}:34/34 local checks passed, including nine-table scopes/exact IDs, duplicate/missing/wrong-scope/external9 rejection, START/INSPECT/COLLECT mock behavior, synthetic acquisition/cache, stream-hash, full mocked worker and required-artifact closure negatives. Python source AST checks passed.

Local R child PID{r['pid']},exit{r['exit_code']}: startup reported LC_* C.UTF-8 warnings, then parse(file) could not open the old env source because the Chinese project path in commandArgs was corrupted. It failed before a syntax-check receipt or version/serializer fixture outputs were produced. This is a local invocation/path issue, not a finding that R source syntax, remote packages or reference object is invalid. Overall local worker PID{parent['pid']},exit{parent['exit_code']}.

## Prepared but not validated
Full new scope adapter, remote source/env/reference/cache/schema/query-file-hash worker, transport lifecycle and collector code exists under the v2 prefix. Stage contract and required-artifact lists were generated. R syntax, base-R fixtures, bundle-manifest generation and full local readiness are incomplete. Real R4.5.3/11packages/toy/ref/queryhash remain NOT_EXECUTED. No automatic execution follows mock PASS.

## Preserved integrity and scope
All paths/bytes/SHA from input_pre verified again in input_post_failure.json. Every original script/source in script_freeze_pre unchanged, documented in script_freeze_post_failure.json. Both prior RETURN packages,36 original inputs, supplementary inputs,STATUS and all memberships unchanged. No SSH/SFTP/download/network, no RDS read, no package install/upgrade, no mapping or M1–M4/C1. Synthetic fixtures are not real Mouse results.

## Minimum recovery proposal, not executed
Controller may authorize only the local R launcher/path boundary correction: retain exact source bytes/hashes, use a verified path encoding or ASCII relative arguments with explicit cwd, and rerun only pending local R parsing/fixtures and subsequent bundle/closure checks. Do not change scientific rules, source versions or reopen remote execution. Preserve the failed launch/logs and validated Python checks. Review the corrected reporting/closeout binding so a local failure cannot be described as completed tests. No patch/relaunch occurred after this error.

## Evidence package
Use output_manifest_local_chain_return.json as the authoritative RETURN supplement. It references the prior generated manifest by hash and includes this correction, actual PID/exit/stdout/stderr, Python successes, R failure, and post-failure integrity. Requirements correspondence table identifies each completed/pending stage. LOCAL CHAIN PREPARED is not claimed.

Suggested next instruction: Authorize only the local R path/encoding and report-binding correction; retain34 successful Python checks, finish pending local tests and return to Controller without network or RDS access.
'''
(D/'LOCAL_CHAIN_executor_evidence_failure_addendum.md').write_text(report,encoding='utf-8')
files=[{'path':str(p.relative_to(D)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(D.rglob('*')) if p.is_file() and p.name!='output_manifest_local_chain_return.json']
save(D/'output_manifest_local_chain_return.json',{'status':'RETURN / LOCAL R SCRIPT PATH ENCODING FAILURE','files':files,'self_excluded':True,'supersedes_completion_claims_in':'LOCAL_CHAIN_executor_evidence.md','prior_manifest_sha256':digest_file(D/'output_manifest_local_chain.json'),'closeout_script':{'path':str(Path(__file__).relative_to(ROOT)).replace('\\','/'),'sha256':digest_file(__file__)},'network_calls':0,'RDS_reads':0,'Python_tests_passed':34,'R_tests':'FAILED_BEFORE_SCRIPT_READ','remote':'NOT_EXECUTED'})
print(json.dumps({'status':'RETURN','files':len(files),'manifest_sha256':digest_file(D/'output_manifest_local_chain_return.json')}))
