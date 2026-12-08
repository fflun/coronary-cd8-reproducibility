"""Close observed remote toy failure from collected evidence only; no connections."""
from MOUSE_CD8_REFERENCE_MAP_01_M0_remote_grant01_orchestrate import ROOT,BASE,D,integrity
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_v2_core import save,digest_file
import json,csv
S=D/'snapshots/1789180878743964300'
integrity('post_return')
before=json.loads((D/'integrity_pre.json').read_text());after=json.loads((D/'integrity_post_return.json').read_text());assert before==after
toy=json.loads((S/'preflight/toy_low_support_output.json').read_text());cap=toy['capture'];mat=cap['comb.nn']
maxima=[max(row[i] for row in mat) for i in range(len(mat[0]))]
author=toy['author'];returned=toy['capture_return'];allna=all(r['functional.cluster'] is None and r['functional.cluster.conf'] is None for r in author)
diag={'source':'collected JSON only; no R rerun','query_order':cap['query_order'],'author_row_order':[r['_row'] for r in author],'author_all8_label_confidence_null':allna,'author_capture_return_equal':author==returned,'max_support_from_exported_JSON':maxima,'all8_below_toy_threshold_0_95':all(x<.95 for x in maxima),'RNG_export_equal':toy['RNG_author']==toy['RNG_capture'],'limitation':'JSON does not preserve all R names/types attributes; cannot certify exact attribute-level cause from this export. Numeric values rounded in JSON not used to claim 1e-12 recomputation.'}
save(D/'low_support_diagnostic.json',diag)
err=json.loads((S/'preflight/environment_error.json').read_text());worker=json.loads((S/'logs/worker_exit.json').read_text())
text=f'''# M0 grant01 executor RETURN evidence

## Status
RETURN / REMOTE LOW-SUPPORT TOY ASSERTION FAILURE

## Actual execution and completed evidence
Grant and14-file runtime SHA verified. Only frozen closure01 caller/adapter used. START first attempt succeeded, supervisor PID3415076; workerPID3415087. One minute later COLLECT obtained full available partial evidence in the same request that observed failure. Adapter correctly locked STOP on REMOTE_ERROR; no later SSH or R retry occurred.

Actual R PID{err['pid']},exit1; time supervisor3415088,workerexit{worker['exit_code']}. R elapsed12.77s,CPU123%,peakRSS842604KiB. Full raw stderr warnings (matrix coercion to dgCMatrix),stdout,PID andexit captured. Both transport requests succeeded; this is not a network rejection.

11 fixed packages actually loaded and passed exact DESCRIPTION+semantic version checks; Matrix DESCRIPTION1.7-4 with packageVersion1.7.4 now verified. jsonlite2.0.0 anddigest0.6.39 recorded. Existing remote pinned_main.R actually exists and matches frozen SHA; staged main/utils hashes match. Actual namespace body/formals checks passed for make.projection andcellstate.predict. These are successful subchecks only, not environment PASS.

## Failure and bounded diagnosis
Phase toy; error: {err['error']}
Failed expression compares is.na(author labels) with as.vector(maximum-support<threshold) using identical(). General/tie/low-support synthetic outputs saved; small-query and the complete toy summary were not reached. No environment_receipt PASS was produced.

Read-only JSON diagnosis: all8 low-support author labels/confidences are null; all8 exported maxima are below0.95; author/capture returned metadata and exported RNG agree; author rows and captured query order are Q1..Q8. This supports value-level agreement, not a scientific discrepancy. R names/type attribute mismatch is a plausible implementation explanation, but JSON loses those attributes, so its exact cause is NOT confirmed. No R was rerun to investigate. No 1e-12 numerical conclusion is inferred from rounded JSON exports.

## Full-chain state and impact
Grant/input/runtime: verified pre/post unchanged. Local prior scope/R/transport tests: accepted and reused, not rerun. Remote package/source/formals: passed subchecks. Remote toy: actual assertion FAILURE. Remote small-query/serializer completion: NOT_EXECUTED. Reference acquisition/schema and query file hash: NOT_EXECUTED. Source reference/query RDS reads=0; mapping/classification/M1-M4/C1 NOT_EXECUTED. No package install,version/seed/threshold/source/membership/STATUS changes.

## Needs Controller decision
Review the low-support logical mask comparison and its source-order/attribute contract using collected outputs. If authorizing targeted engineering revision, require separate exact order checks and typed/value comparison with mismatch negative fixtures; do not change0.95 toy threshold or real classification parameters. This executor has not edited any of the14 frozen runtime files, patched the assertion, rerun R or bypassed STOP. This is not reference-input failure or Mouse biological negative evidence.

## Outputs
output_manifest_remote_RETURN.json indexes this complete partial package. snapshot1789180878743964300 contains actual remotely collected code/source/preflight/log files. Transport state/raw records preserve request hashes,start and collection evidence. low_support_diagnostic.json documents the bounded local JSON check. integrity_pre.json andintegrity_post_return.json preserve original36/runtime14/grant/local evidence.

Suggested next instruction: Adjudicate a minimal low-support assertion/type-order repair from existing evidence, preserve current actual remote failure, and authorize only the required targeted validation before any M0 continuation.
'''
(D/'M0_remote_RETURN_executor_evidence.md').write_text(text,encoding='utf-8')
files=[{'path':str(p.relative_to(D)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted(D.rglob('*')) if p.is_file() and p.name!='output_manifest_remote_RETURN.json']
helpers=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':digest_file(p)} for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0_remote_grant01_*.py'))]
save(D/'output_manifest_remote_RETURN.json',{'status':'RETURN / REMOTE LOW-SUPPORT TOY ASSERTION FAILURE','files':files,'helpers':helpers,'self_excluded':True,'query_RDS_reads':0,'reference_RDS_reads':0,'reference_queryhash':'NOT_EXECUTED','runtime14_unchanged':True})
print(json.dumps({'status':'RETURN','files':len(files),'manifest_sha256':digest_file(D/'output_manifest_remote_RETURN.json'),'diagnostic':diag}))
