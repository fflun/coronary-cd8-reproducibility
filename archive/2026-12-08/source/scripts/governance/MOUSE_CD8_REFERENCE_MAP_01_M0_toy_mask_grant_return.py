"""Local-only closeout of actual reference HTTP403; no retry/network/RDS."""
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_grant_orchestrate import ROOT,BASE,D,integrity,GRANT,FREEZE,LOCAL
from MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_completion01_core import save,digest_file
import json,csv
S=D/'snapshots/1789182154246261900'
integrity('post_return');assert json.loads((D/'integrity_pre.json').read_text())==json.loads((D/'integrity_post_return.json').read_text())
env=json.loads((S/'preflight/environment_receipt.json').read_text());assert env['status']=='PASS' and env['RDS_reads']==0
toys=list(csv.DictReader((S/'preflight/toy_gate_checks.csv').open(encoding='utf-8-sig')));assert len(toys)==4 and all(r['status']=='PASS' for r in toys)
acq=json.loads((S/'logs/reference_acquisition.json').read_text());assert len(acq['attempts'])==2 and all('403' in r['error'] for r in acq['attempts'])
report='''# M0 toy-mask grant — executor RETURN evidence

## Status
RETURN / FIXED REFERENCE ACQUISITION HTTP403

M0 remains incomplete. Real environment gate passed; reference input lock not available. This is a fixed-source access failure, not a reference-contract or biological failure.

## Actual execution
Only new13-runtime/grant-bound entry used. START first SSH attempt succeeded,supervisorPID3439125,worker3439133. One bounded COLLECT obtained all available partial files and actualworkerexit1. Persistent REMOTE_ERROR STOP retained; no later SSH/HTTP retries or runtime modifications.

R PID3439136 (time supervisor3439135) exit0.12.85s,CPU122%,peakRSS918808KiB. Fixed R4.5.3/11packages exactDESCRIPTION+semantic version and actual pinned namespace body/formals verified. Canonical author_cellstate_predict.R generated and consumed successfully; function diff saved. No install/upgrade.

All four actual tiny toys PASS: general ref30/query8/k5, tie6/8/k6 with8ties, low_support30/8/k5 threshold0.95 with8NA, small_query30/2/k5. Seed20260911; returned metadata/order/RNG equality passed, actual in-memory reconstruction maximum error0 for all cases. Six actual serializer positive/negative checks passed. This coherent synthetic suite is new real execution, not re-labeled old JSON output or biological query analysis.

low_support_mask.dput records both masks as logical,length8,noNA,no dimensions; actual has uniqueQ1..Q8 names,expected no names; eightTRUE values and explicit query/label order match. Thus this run demonstrates names-only attribute difference in the low-support comparison; it does not imply any target identity result. Lossless raw artifact retained.

## Fixed reference failure
Fixed https://ndownloader.figshare.com/files/41398167 returned HTTP403 on attempt1 at2026-09-12T03:01:13.745097–03:01:14.478307UTC and on sole retry at03:01:44.479508–03:01:45.115557UTC. Both partial_bytes=0; no reference bytes/hash/schema receipt acquired. Worker reports reference_acquisition phase HTTPError403 then exit1. No alternate URL/reference,credentials,browser workaround or further attempt made. Logs preserve actual error text/timing; HTTP response body/headers were not captured by the frozen downloader, so the precise upstream cause is not established. Do not infer paid/nonexistent file or permanently unavailable server.

## Completed / pending and integrity
Completed: actual version/source/interface/mask/toy/serializer/environment gate, source hash provenance, process/resource/warnings receipts. Pending: fixed reference acquisition/actualSHA, single reference schema and query FILE hash; NOT_EXECUTED rather than PASS. Reference RDS reads0; query RDS reads0; mapping/classification/M1–M4/C1 NOT_EXECUTED. No scientific parameter/member/STATUS changes. Original36/newruntime13/task/addendum/old compatiblelocal evidence/new35-file local evidence pre/post verified unchanged. Earlier failed roots untouched.

## Handoff
Controller should retain this successful environment receipt and diagnose/authorize minimal acquisition-only recovery for the same fixedfile/bytes/MD5. Do not rerun successful environment or replace the reference to bypass the source restriction. Exact acquisition recovery, any required transport change and subsequent reference/schema/queryhash completion require Controller direction. Executor stopped at current RETURN.

Primary index: output_manifest_toy_mask_remote_RETURN.json. It includes actual snapshot1789182154246261900, all transport logs, request hashes, environment artifacts,warnings,downloadattempts,workerexit,pre/post,helper hashes and all authority references. No successful M0 manifest fabricated.

Suggested next instruction: Accept the actual environment subgate evidence and adjudicate fixedfile41398167 acquisition-only recovery; preserve failures and do not change reference/membership or authorize mapping.
'''
(D/'M0_toy_mask_remote_RETURN_executor_evidence.md').write_text(report,encoding='utf-8')
paths=[GRANT,FREEZE,LOCAL,BASE/'m0_toy_mask_completion01_local/output_manifest_toy_mask_local.json',ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_toy_mask_completion01.md',ROOT/'reports/tasks/MOUSE-CD8-REFERENCE-MAP-01_M0_toy_mask_completion01_filename_addendum.md',ROOT/'reports/MOUSE-CD8-REFERENCE-MAP-01_M0_toy_mask_local_acceptance_v1.md']
authorities=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in paths]
files=[{'path':str(p.relative_to(D)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(D.rglob('*')) if p.is_file() and p.name!='output_manifest_toy_mask_remote_RETURN.json']
helpers=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0_toy_mask_grant_*.py'))]
save(D/'output_manifest_toy_mask_remote_RETURN.json',{'status':'RETURN / FIXED REFERENCE ACQUISITION HTTP403','files':files,'helpers':helpers,'authorities':authorities,'self_excluded':True,'environment_actual':'PASS','reference_query_hash':'NOT_EXECUTED','reference_RDS_reads':0,'query_RDS_reads':0,'runtime13_unchanged':True})
print(json.dumps({'status':'RETURN','files':len(files),'manifest_sha256':digest_file(D/'output_manifest_toy_mask_remote_RETURN.json')}))
