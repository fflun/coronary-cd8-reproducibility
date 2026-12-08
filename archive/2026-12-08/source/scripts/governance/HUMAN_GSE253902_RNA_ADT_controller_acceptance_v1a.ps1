# Controller evidence checks only: file integrity, stored receipts, and live process identity.
# Does not load expression objects, invoke analysis/model scripts, or recalculate statistics.
$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '../..')).Path
Set-Location -LiteralPath $root
$task = 'HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01'
$run = 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01'
$review = 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/controller_acceptance01'
if (Test-Path -LiteralPath $review) { throw 'Review directory exists; inspect receipt rather than restart.' }
New-Item -ItemType Directory -Path $review | Out-Null
Copy-Item -LiteralPath PROJECT_CURRENT.md -Destination (Join-Path $review 'PROJECT_CURRENT.before.md')
function Save-ReviewJson($name,$value) {
  $path=Join-Path $review $name
  if(Test-Path -LiteralPath $path){throw "Refusing overwrite: $path"}
  $value | ConvertTo-Json -Depth 12 | Set-Content -LiteralPath $path -Encoding utf8
}
function File-Record($path) {
  $f=Get-Item -LiteralPath $path
  [pscustomobject]@{path=$path;bytes=$f.Length;sha256=(Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant()}
}
function Verify-Records($rows,$label) {
  foreach($r in $rows) {
    $n=File-Record $r.path
    if($n.bytes -ne [long]$r.bytes -or $n.sha256 -ne $r.sha256){throw "Integrity conflict: $label / $($r.path)"}
  }
  [pscustomobject]@{scope=$label;records=@($rows).Count;all_unchanged=$true}
}
$manifest="results/tables/${task}_output_manifest_v1a.csv"
$manifestRecord=File-Record $manifest
if($manifestRecord.sha256 -ne '746ab5b8868800b466eef4e66b3c0bee671a2118ab448dffc0e57f2cdcf03d56'){throw 'Unexpected submitted manifest version'}
$checks=@()
$checks+=Verify-Records @(Import-Csv -LiteralPath $manifest) 'submitted_outputs'
$checks+=Verify-Records @((Get-Content -LiteralPath "results/tables/${task}_input_post_integrity_v1a.json" -Raw | ConvertFrom-Json)) 'protected_input_records'
$checks+=Verify-Records @(Import-Csv -LiteralPath "results/tables/${task}_M0_output_manifest_v1.csv") 'original_M0_evidence'
$preserved=Get-Content -LiteralPath "$run/primary_only_continuation01/preserved_patient_artifacts_post.json" -Raw | ConvertFrom-Json
$checks+=Verify-Records @($preserved.records) 'reused_patient_and_implementation_artifacts'
$freeze=Get-Content -LiteralPath "results/tables/${task}_erratum_freeze_v1a.json" -Raw | ConvertFrom-Json
$checks+=Verify-Records @($freeze.old_taskbook,$freeze.old_specification,$freeze.taskbook,$freeze.specification,$freeze.old_evidence_manifest) 'frozen_design_records'
$storedChecks=@()
foreach($spec in @(@('independent_full_checks','pass_check',306),@('independent_result_checks','passed',14),@('computation_QC','pass',9))) {
  $r=@(Import-Csv -LiteralPath "results/tables/${task}_$($spec[0])_v1a.csv")
  if($r.Count -ne $spec[2] -or @($r|Where-Object {$_.($spec[1]) -ne 'true'}).Count){throw 'Stored numerical receipt failure'}
  $storedChecks+=[pscustomobject]@{name=$spec[0];stored_checks=$r.Count;all_passed=$true;rerun=$false}
}
$models=@(foreach($p in @('carotid_5','carotid_7','carotid_8','carotid_10','carotid_11','carotid_12')) {
  $r=Get-Content -LiteralPath "$run/patients/$p/M2_receipt.json" -Raw | ConvertFrom-Json
  $expected=if($p -eq 'carotid_10'){'NOT_COMPLETED_USER_AUTHORIZED_TERMINATION'}else{'no available data for fitting'}
  if($r.finite_model_entries -ne 0 -or $r.model_error -ne $expected -or $r.effective_pseudocount -ne 1 -or $r.'define.pseudocount' -ne $false){throw "M2 receipt conflict: $p"}
  [pscustomobject]@{patient=$p;model_result='NA';reason=$r.model_error;effective_pseudocount=1;native_define_pseudocount=$false}
})
$names=@('Rscript.exe','Rterm.exe','R.exe','python.exe','pythonw.exe')
$processes=@(Get-CimInstance Win32_Process | Where-Object { $_.Name -in $names -and $_.CommandLine -like '*HUMAN_GSE253902_RNA_ADT_*' } | Select-Object ProcessId,ParentProcessId,Name,CreationDate,CommandLine)
$queryNote='Exact executable-name allowlist plus task-script command substring; no PID-only assumptions and no process termination'
$oldPattern='^(Rscript|Rterm|R|python|pythonw)\\.exe$'
$regression=[pscustomobject]@{example='Rscript.exe';old_regex_matches=('Rscript.exe' -match $oldPattern);exact_name_matches=('Rscript.exe' -in $names)}
if($regression.old_regex_matches -or -not $regression.exact_name_matches){throw 'Unexpected synthetic process-filter result'}
Save-ReviewJson 'process_identity_supplement.json' ([pscustomobject]@{captured_at=(Get-Date -Format o);relevant_running_processes=$processes.Count;processes=$processes;method=$queryNote;synthetic_filter_check=$regression;supersedes_only='run01/resume01/process_stop_receipt.json no-running-process query validity';original_receipt_preserved=$true;scientific_computation=$false})
if($processes.Count){throw 'Task scientific process still running: do not close'}
$active=File-Record "logs/${task}_v1a.log"
$sealed=File-Record "logs/${task}_v1a.log.sealed"
if($active.sha256 -ne $sealed.sha256){throw 'Execution log seal conflict'}
$status=File-Record STATUS.md
if($status.sha256 -ne (File-Record "$run/STATUS.md.before").sha256){throw 'Historical STATUS drift'}
$automation=Select-String -LiteralPath 'C:/Users/CYZ20/.codex/automations/gse253902-v1a/automation.toml' -Pattern '^status\s*=\s*"PAUSED"'
if(-not $automation){throw 'Existing follow-up is not paused'}
Save-ReviewJson 'evidence_receipt.json' ([pscustomobject]@{captured_at=(Get-Date -Format o);review_scope='Formal controller acceptance of submitted v1a; no new scientific computations';submitted_manifest=$manifestRecord;integrity_checks=$checks;reused_numerical_checks=$storedChecks;model_dispositions=$models;active_log=$active;sealed_log=$sealed;STATUS=$status;heartbeat='PAUSED';scientific_results_modified=$false;source_objects_loaded=$false;analysis_scripts_invoked=$false;process_termination=$false})
[pscustomobject]@{status='CONTROLLER EVIDENCE CHECK COMPLETE';integrity=$checks;active_task_processes=$processes.Count;new_scientific_computations=0;old_process_filter_issue='DOCUMENTED; EXACT-NAME LIVE CHECK PASSED'} | ConvertTo-Json -Depth 5
