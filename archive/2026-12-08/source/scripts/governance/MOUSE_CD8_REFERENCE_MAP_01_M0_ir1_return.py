"""Seal local IR1 failure, no SSH or gate rerun."""
from MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_local import ROOT,BASE,D,sha,save,audit
import csv,json,datetime
_,post=audit('post_return')
assert post==json.loads((D/'input/integrity_pre.json').read_text())
anchor=list(csv.DictReader((ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/layer_membership_v1.csv').open(encoding='utf-8-sig')))
target=list(csv.DictReader((ROOT/'results/MA_GDT_ALIAS_TR1_v1/run02/tables/targeted_70_9_13_shadow.csv').open(encoding='utf-8-sig')))
keys={x['cell_key'] for x in anchor};summary=[]
for name in sorted({x['set_name'] for x in target}):
 rs=[x for x in target if x['set_name']==name]
 summary.append({'set_name':name,'rows':len(rs),'in_atlas':sum(x['cell_key'] in keys for x in rs),'outside_atlas':sum(x['cell_key'] not in keys for x in rs),'composite_unique':len({(x['set_name'],x['cell_key']) for x in rs})==len(rs)})
save(D/'tables/targeted_scope_diagnostic.json',summary)
save(D/'logs/local_failure_receipt.json',{'command':'python scripts/governance/MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_local.py pre','tool_chunk':'f8380b','exit_code':1,'error':'AssertionError at subset assertion {r[cell_key] for r in rs} <= keys','phase':'local sidecar gate','SSH_attempts':0,'R_executions':0,'RDS_reads':0,'timestamp_closeout':datetime.datetime.now(datetime.timezone.utc).isoformat(),'note':'Original tool stdout/stderr error retained in conversation and transcribed here; no remote run was attempted.'})
report='''# M0-IR1 executor evidence — local implementation RETURN

## Status
RETURN / LOCAL SIDECAR SCOPE ASSERTION ERROR

M0 not complete. No SSH, R execution, package install, reference download/read, query file read/hash, mapping or classification occurred in IR1. This is an executor-added false assertion, not frozen input drift or scientific failure.

## Requirements / actual execution / failure
Read Controller review, complete M0-IR1 appendix and freeze. Original36 inputs,10 IR1 inputs,previous36 files+6 scripts verified unchanged before/after. Prepared independent new environment and transport scripts; old scripts/STOP/RETURN manifests/STATUS untouched. Local `...M0_ir1_local.py pre` exit1 at line29 before script_freeze generation or SSH. Script hashes in this RETURN manifest are post-preflight provenance, not falsely claimed as a completed pre-execution script freeze.

Faulty check: after correctly using (set_name,cell_key) as composite key, implementation additionally required every cell in targeted_70_9_13_shadow.csv to belong to the 1757 atlas. That is not the correct contract for its historical HOLD population.

Actual diagnostic: original70 =70 rows,70 in atlas,0 outside; original13joint =13 rows,13 in atlas,0 outside; original9 =9 rows,0 in atlas,9 outside. Composite keys are unique in all3 sets. Frozen gamma-delta adjudication confirms original9 HOLD preserved; it separately warns that 9 DROP-to-HOLD changes are not this original9 collection. No cells were added, dropped or reclassified.

## Full-chain correspondence
|Requirement|Evidence / implementation|Gap / impact|Minimum correction proposed only|
|---|---|---|---|
|Frozen authority|Original36,IR1 inputs,old42 outputs/scripts match|No hash drift|Keep originals untouched|
|Sidecars by actual scope/grain|Full1757 anchor; targeted composite key recognized|Added whole-table atlas subset assertion rejects9 legitimate out-of-atlas HOLD|Separate original70/original13 atlas membership from original9 external HOLD; report external keys without importing them|
|Script freeze before remote execution|Prepared new scripts;local gate stopped before freeze|No completed script-freeze receipt|After authorized one-pass local gate correction, freeze exact code before SSH|
|Version/source/toy/serializer repairs|New code prepared under IR1|NOT_EXECUTED, no actual Matrix DESCRIPTION/source proof|Do not claim PASS or change versions; preserve pending E1-E4 checks|
|Remote prior PID/exit|Not reached|No fresh remote-state evidence|Only after scoped recovery, check original receipts and any active processes|
|Reference/query hash/schema|Not reached|M0 incomplete|Keep source query read0; execute only after actual env/toy pass|
|Failure stop|Local error preserved;no patch/relaunch|No successful M0 claim|Controller adjudicates minimum local scope correction|

## Scope and recommendations
No new biological criterion is needed. Proposed correction is an exact implementation of historical set scopes; original9 must remain excluded from the1757 query, but its sidecar evidence retained. Do not turn it into an atlas inclusion to pass the faulty assertion. No repeated local gate or remote environment attempt after the failure. Other sidecars not yet processed by this failed gate remain NOT_EVALUATED, not PASS. IR1 remains incomplete.

Output index: output_manifest_M0_ir1.json in this m0_ir1_01 directory. Includes local integrity records, diagnosis, failure receipt, new script hashes and prior manifest hash references. Missing environment/toy/reference artifacts explicitly listed. Report is handed to Controller; no STATUS change.

Suggested next instruction: Approve only the local sidecar scope correction (70/13 internal, original9 external HOLD) and end-to-end static audit, preserve all evidence, then resume original pending M0 without changing1757 membership or any scientific rule.
'''
(D/'M0_ir1_executor_evidence.md').write_text(report,encoding='utf-8')
save(D/'progress_return.json',{'status':'RETURN / LOCAL SIDECAR SCOPE ASSERTION ERROR','next':'Controller decision on original9 external HOLD scope; no retry without authority','SSH_attempts':0,'RDS_reads':0,'remote_execution':'NOT_EXECUTED'})
files=[{'path':str(p.relative_to(D)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted(D.rglob('*')) if p.is_file() and p.name!='output_manifest_M0_ir1.json']
scripts=[{'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)} for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0_ir1_*')) if p.is_file()]
save(D/'output_manifest_M0_ir1.json',{'status':'RETURN / LOCAL SIDECAR SCOPE ASSERTION ERROR','files':files,'scripts':scripts,'self_excluded':True,'prior_manifest_sha256':sha(BASE/'resume01/output_manifest_return.json'),'missing':['completed_sidecar_audit','preexecution_script_freeze','actual_environment_and_toy_receipts','reference_file_receipt','reference_contract','query_file_hash','remote_PID_and_exit']})
print(json.dumps({'status':'RETURN','manifest_sha256':sha(D/'output_manifest_M0_ir1.json'),'files':len(files),'scripts':len(scripts)}))
