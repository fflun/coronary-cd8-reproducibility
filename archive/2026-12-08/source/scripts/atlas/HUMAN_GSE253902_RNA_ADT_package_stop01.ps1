# Package stop-only evidence. No R invocation or expression data access.
$ErrorActionPreference='Stop'
$projectRoot=Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
$runRel='results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01'
$outRel="$runRel/diagnostics/authorized_stop01_attempt02"
$outDir=Join-Path $projectRoot $outRel
$utf8=New-Object System.Text.UTF8Encoding($false)
function Save-Json($name,$data){
    $path=Join-Path $outDir $name
    if(Test-Path -LiteralPath $path){throw "Evidence exists: $name"}
    [IO.File]::WriteAllText($path,($data|ConvertTo-Json -Depth 12),$utf8)
}
function Fingerprint($path){
    $file=Get-Item -LiteralPath $path
    [ordered]@{path=$file.FullName.Substring($projectRoot.Length+1).Replace('\','/');bytes=$file.Length;sha256=(Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant()}
}
$protected=Get-Content -LiteralPath (Join-Path $outDir 'protected_pre.json') -Raw|ConvertFrom-Json
foreach($entry in $protected){
    if($entry.path -ne 'PROJECT_CURRENT.md' -and (Fingerprint (Join-Path $projectRoot $entry.path)).sha256 -ne $entry.sha256){throw "Protected file changed: $($entry.path)"}
}
Save-Json 'administrative_change.json' ([ordered]@{time=(Get-Date).ToString('o');file='PROJECT_CURRENT.md';before=(Fingerprint (Join-Path $outDir 'PROJECT_CURRENT.before.md'));after=(Fingerprint (Join-Path $projectRoot 'PROJECT_CURRENT.md'));reason='Record user-authorized stop and plan-only pending continuation; historical sections preserved';STATUS_unchanged=$true;taskbook_and_scientific_scripts_unchanged=$true})
$config=Get-Content -LiteralPath 'C:/Users/CYZ20/.codex/automations/gse253902-v1a/automation.toml'
$paused=[bool]($config -match '^status = "PAUSED"$')
if(!$paused){throw 'Heartbeat not confirmed paused'}
Save-Json 'automation_pause_receipt.json' ([ordered]@{automation_id='gse253902-v1a';status='PAUSED';verified_at=(Get-Date).ToString('o');reason='User requested stop receipt and plan only; no automatic continuation'})
$processes=@(Get-CimInstance Win32_Process -Filter "Name='Rscript.exe' OR Name='Rterm.exe' OR Name='python.exe'"|Where-Object {$_.CommandLine -match 'HUMAN_GSE253902_RNA_ADT_(execute|resume|tail)_v1a'})
if($processes.Count){throw 'Related original run process still present; inspect instead of claiming final stop'}
$stageRows=@(foreach($patient in @('carotid_5','carotid_7','carotid_8','carotid_10','carotid_11','carotid_12')){
    foreach($stage in @('M1','M2','M3','M4')){
        $p=Join-Path $projectRoot "$runRel/patients/$patient/${stage}_receipt.json"
        $exists=Test-Path -LiteralPath $p
        $receipt=if($exists){Get-Content -LiteralPath $p -Raw|ConvertFrom-Json}else{$null}
        [ordered]@{patient=$patient;stage=$stage;receipt_exists=$exists;status=if($exists){$receipt.status}else{'NOT_COMPLETE'};fingerprint=if($exists){Fingerprint $p}else{$null}}
    }
})
Save-Json 'remaining_stage_receipt_inventory.json' $stageRows
Save-Json 'stop_only_completion.json' ([ordered]@{status='STOP RECEIPT AND PLAN DELIVERED / NO CONTINUATION EXECUTED';time=(Get-Date).ToString('o');relevant_original_processes=0;heartbeat_status='PAUSED';M2_primary_cache_created=$false;remaining_scores_or_comparisons_started=$false;next_plan_authorized=$false})
$log=Join-Path $projectRoot 'logs/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_authorized_stop_20260926.log'
if((Test-Path -LiteralPath $log) -or (Test-Path -LiteralPath "$log.sealed")){throw 'Stop-only log already exists'}
$lines=@(Get-Content -LiteralPath (Join-Path $projectRoot "$runRel/diagnostics/authorized_stop01/stop_execution.jsonl")) + @(Get-Content -LiteralPath (Join-Path $outDir 'stop_execution.jsonl'))
$lines+=([ordered]@{event='STOP_ONLY_EVIDENCE_PACKAGED';time=(Get-Date).ToString('o');heartbeat='PAUSED';continuation_executed=$false}|ConvertTo-Json -Compress)
[IO.File]::WriteAllLines($log,$lines,$utf8)
Copy-Item -LiteralPath $log -Destination "$log.sealed"
$paths=@(Get-ChildItem -LiteralPath (Join-Path $projectRoot "$runRel/diagnostics/authorized_stop01"),(Join-Path $projectRoot $outRel) -Recurse -File | Select-Object -ExpandProperty FullName)
$paths+=@($log,"$log.sealed",(Join-Path $projectRoot 'scripts/atlas/HUMAN_GSE253902_RNA_ADT_authorized_stop01.ps1'),(Join-Path $projectRoot 'scripts/atlas/HUMAN_GSE253902_RNA_ADT_package_stop01.ps1'),(Join-Path $projectRoot 'reports/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_authorized_stop_and_minimal_continuation_20260926.md'))
$artifacts=@($paths|Sort-Object -Unique|ForEach-Object {Fingerprint $_})
Save-Json 'stop_evidence_manifest.json' ([ordered]@{generated_at=(Get-Date).ToString('o');scope='Stop-only evidence, not complete scientific result package';artifacts=$artifacts})
foreach($entry in $artifacts){$check=Fingerprint (Join-Path $projectRoot $entry.path);if($check.sha256 -ne $entry.sha256 -or $check.bytes -ne $entry.bytes){throw "Manifest mismatch: $($entry.path)"}}
[ordered]@{status='STOP_ONLY_EVIDENCE_COMPLETE';artifacts_verified=$artifacts.Count;relevant_running_processes=0;heartbeat_paused=$true;remaining_analysis_executed=$false}|ConvertTo-Json
