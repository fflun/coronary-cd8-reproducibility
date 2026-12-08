# Evidence packaging only: no signals, matrix reads, model invocation or state edits.
$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
$runRel = 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01'
$diagnosticRel = "$runRel/diagnostics/longrun01"
$diagnosticDir = Join-Path $projectRoot $diagnosticRel
foreach ($name in @('final_observation.json','diagnostic_log.jsonl','artifact_manifest.json')) {
    if (Test-Path -LiteralPath (Join-Path $diagnosticDir $name)) { throw "Existing evidence: $name" }
}
$utf8 = New-Object System.Text.UTF8Encoding($false)
function Save-Json($name,$data) {
    [IO.File]::WriteAllText((Join-Path $diagnosticDir $name), ($data | ConvertTo-Json -Depth 10), $utf8)
}
$observed = Get-CimInstance Win32_Process -Filter 'ProcessId=26716'
if ($observed) {
    if ($observed.CommandLine -notlike '*HUMAN_GSE253902_RNA_ADT_execute_v1a.R background 4*' -or
        $observed.CreationDate.ToString('yyyy-MM-ddTHH:mm:ss') -ne '2026-09-26T09:58:20') {
        throw 'PID identity mismatch; do not treat as original process'
    }
}
$objects = @('patients/carotid_10/M2_receipt.json','numeric_stages_complete.json','tail_return.json','background_4.stdout','background_4.stderr') | ForEach-Object {
    $p = Join-Path $projectRoot "$runRel/$_"
    $item = Get-Item -LiteralPath $p -ErrorAction SilentlyContinue
    [ordered]@{path="$runRel/$_";exists=[bool]$item;bytes=if($item){$item.Length}else{$null};modified=if($item){$item.LastWriteTime.ToString('o')}else{$null}}
}
$processEvidence = if($observed){[ordered]@{pid=$observed.ProcessId;parent_pid=$observed.ParentProcessId;creation_date=$observed.CreationDate.ToString('o');command=$observed.CommandLine;cpu_seconds=(Get-Process -Id 26716).CPU}}else{$null}
Save-Json 'final_observation.json' ([ordered]@{captured_at=(Get-Date).ToString('o');process=$processEvidence;files=@($objects);process_signaled=$false;new_model_started=$false})
$events = @(
    [ordered]@{event='SCOPE';detail='Read-only original carotid_10 long-run diagnosis; bounded disposition proposal only'},
    [ordered]@{event='DIAGNOSTIC_LOCALE_REPAIR';detail='Initial metadata-only R package introspection failed resolving Chinese private library under diagnostic locale; UTF-8 LC_CTYPE in diagnostic script fixed path resolution. Original process and installed packages untouched.'},
    [ordered]@{event='FINDING';detail='Sustained single-core CPU; actual mclust qclass unbounded constant-subset initialization is a strong implementation suspect, exact runtime site not confirmed'},
    [ordered]@{event='PROPOSAL_NOT_EXECUTED';wait_until='2026-09-26T14:00:00+08:00';detail='No automatic kill; user authorization required to stop verified original model or implement timeout continuation'},
    [ordered]@{event='DIAGNOSTIC_COMPLETE';time=(Get-Date).ToString('o');new_model_started=$false;real_matrix_read=$false;process_signaled=$false;scientific_parameters_changed=$false;project_current_edited=$false;status_edited=$false}
)
[IO.File]::WriteAllLines((Join-Path $diagnosticDir 'diagnostic_log.jsonl'), @($events | ForEach-Object {$_ | ConvertTo-Json -Compress -Depth 5}), $utf8)
$newPaths = @(
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_longrun_readonly.ps1',
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_longrun_package_readonly.R',
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_qclass_bounded_diagnostic.R',
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_longrun_close_diagnostic.ps1',
    'reports/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_carotid10_longrun_diagnosis_20260926.md'
) + @(Get-ChildItem -LiteralPath $diagnosticDir -File | ForEach-Object {"$diagnosticRel/$($_.Name)"})
$sourcePaths = @(
    "$runRel/background_input_degeneracy.csv",
    'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/dsb_ModelNegativeADTnorm_canonical_source.R',
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_execute_v1a.R',
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_resume_v1a.py',
    'scripts/atlas/HUMAN_GSE253902_RNA_ADT_tail_v1a.py'
)
$records = foreach($rel in ($newPaths + $sourcePaths)) {
    $p = Join-Path $projectRoot $rel
    [ordered]@{path=$rel;role=if($rel -in $sourcePaths){'READ_ONLY_EXISTING_SOURCE'}else{'NEW_DIAGNOSTIC_ARTIFACT'};bytes=(Get-Item -LiteralPath $p).Length;sha256=(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLowerInvariant()}
}
Save-Json 'artifact_manifest.json' ([ordered]@{generated_at=(Get-Date).ToString('o');scope='Diagnostic artifacts only; live original execution log is not sealed';artifacts=@($records)})
[ordered]@{diagnostic_complete=$true;manifest_entries=$records.Count;model_signaled=$false;original_process_present=[bool]$observed} | ConvertTo-Json
