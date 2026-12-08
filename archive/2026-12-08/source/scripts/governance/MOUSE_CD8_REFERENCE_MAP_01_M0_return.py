"""Local-only interrupted M0 evidence closeout; no transport."""
from MOUSE_CD8_REFERENCE_MAP_01_M0_transport import ROOT,RUN,inputs,save,sha
import csv,json,datetime,difflib
rows=inputs('post');pre=json.loads((RUN/'input/local_pre.json').read_text())
assert rows==pre
for name in ('input_manifest.csv','input_pre_post.csv'):
 p=RUN/'tables'/name;p.parent.mkdir(exist_ok=True)
 with p.open('x',newline='',encoding='utf-8-sig') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
status={'status':'RETURN / CONNECTION BLOCKED','reason':'Exceeded MaxStartups on both permitted SSH attempts','remote_exec_confirmed':False,'environment':'NOT_EXECUTED','toy':'NOT_EXECUTED','reference_acquisition':'NOT_EXECUTED','reference_schema':'NOT_EXECUTED','query_file_hash':'NOT_EXECUTED','query_RDS_reads':0,'reference_RDS_reads':0,'projection':'NOT_EXECUTED','classification':'NOT_EXECUTED','local_input_pre_post':'36/36 unchanged','next':'User checks server SSH admission; explicit recovery authorization required. Resume original M0 without restarting successful steps.'}
save(RUN/'progress_return.json',status)
save(RUN/'logs/local_closeout_receipt.json',{'time':datetime.datetime.now(datetime.timezone.utc).isoformat(),'input_preserved':True,'network_calls':0,'RDS_reads':0})
text='''# MOUSE-CD8-REFERENCE-MAP-01 M0 executor evidence — RETURN

## Execution status
RETURN / CONNECTION BLOCKED / AWAITING USER SERVER CHECK

This is an actual bounded connection failure, not environment/interface test failure or a biological result. M0 remains incomplete. No reference lock is requested.

## What was done / inputs
Read full frozen formal taskbook, both v2 designs, M0 resume dispatch and Controller review. Verified original authorization manifest SHA256 and all 36 local frozen input bytes/SHA256 before and after (36/36 unchanged). Resume dispatch SHA256 matched 69bb853a9fb69eed2ae499aa0c0b5aabab6f22f432094625560ae1fe1d7f7a03.
Prepared reproducible single-thread environment/toy script and transport script. Preparation is not execution or PASS. Saved scope checkpoint to prevent reverting to reconnect-only scope after compaction.

## Actual failure evidence
2026-09-12 01:00:24 UTC (09:00:24 UTC+8): SSH attempt1 and the sole retry both exited255, no timeout. Both protocol logs show `kex_exchange_identification: banner line 0: Exceeded MaxStartups`, followed by connection closed. Neither reached authentication/remote command execution. This indicates SSH admission rejection; no claim about server RAM/CPU or R package health is supported.
Persistent STOP saved. No alternate host/window/transport used. No remote R PID or R exit receipt exists because the remote command never ran; these are NOT_AVAILABLE, not fabricated zero/success.

## Completed / pending
- Verified: full instruction read, 36 local input hashes, actual two-attempt failure logs, unchanged STATUS/frozen local inputs.
- Prepared only: environment/version/source/formals/capture/toy/serializer script; not run, not validated.
- Pending: current remote run/PID, sidecar grain/key audit, actual environment/toy gate, reference cache/download bytes/MD5/SHA256, single reference schema read, query file hash and remote pre/post, successful full M0 package.
- source_query_RDS_reads=0; source_reference_RDS_reads=0; projection/classification/M1–M4/C1=NOT_EXECUTED.

## Changes from plan / QC / limitations
No scientific or membership changes. Local pre/post PASS only; all remote gates NOT_EXECUTED. Existing reconnect evidence and all failed-attempt files preserved. No STATUS update. Data-quality skill used only to plan grain/NA checks; no completed sidecar-quality claim.

## Needs Controller / user decision
Please check server SSH admission/MaxStartups before explicitly authorizing connection recovery. Do not change frozen inputs, reference, seed or scientific method. After recovery resume pending original M0 items, not mapping.

## Outputs
All current evidence is under `results/MOUSE_CD8_REFERENCE_MAP_01_v1/run01/`, indexed by `output_manifest_M0.json`; that manifest explicitly identifies incomplete requirements. Main logs: `logs/env01/attempt1/` and `attempt2/`, each with stdout, stderr and receipt; `logs/STOP.json`; `input/local_pre.json`, `input/local_post.json`; `tables/input_manifest.csv`, `tables/input_pre_post.csv`; `progress_return.json`.

Suggested next instruction: Check and restore biotrainee.cn:8061 SSH admission, then authorize the sole Executor to resume unfinished M0; no query read or mapping.
'''
p=RUN/'reports/MOUSE-CD8-REFERENCE-MAP-01_M0_executor_evidence.md';p.parent.mkdir(exist_ok=True);p.write_text(text,encoding='utf-8')
files=[]
for p in sorted(RUN.rglob('*')):
 if p.is_file() and p.name!='output_manifest_M0.json':files.append({'path':str(p.relative_to(RUN)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
scripts=[]
for p in sorted((ROOT/'scripts/governance').glob('MOUSE_CD8_REFERENCE_MAP_01_M0*')):
 if p.is_file():scripts.append({'path':str(p.relative_to(ROOT)).replace('\\','/'),'bytes':p.stat().st_size,'sha256':sha(p)})
save(RUN/'output_manifest_M0.json',{'status':status,'self_excluded':True,'files':files,'scripts':scripts,'required_missing':['environment_receipt.json','sessionInfo.txt','toy_gate_checks.csv','reference_file_receipt.json','reference_contract.csv','species_orthology_branch_audit.csv','query_file_hash_receipt.json','actual_remote_PID_and_exit']})
print(json.dumps({'status':status['status'],'files':len(files),'scripts':len(scripts),'manifest_sha256':sha(RUN/'output_manifest_M0.json')}))
