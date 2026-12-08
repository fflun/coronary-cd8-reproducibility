# User-authorized stop of the verified original carotid_10 R process only.
# No process tree kill, model restart, scientific computation or fabricated M2 receipt.
param([ValidateSet('authorized_stop01','authorized_stop01_attempt02')][string]$EvidenceName='authorized_stop01')
$ErrorActionPreference='Stop'
$projectRoot=Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
$runRel='results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01'
$runDir=Join-Path $projectRoot $runRel
$outDir=Join-Path $runDir "diagnostics/$EvidenceName"
if(Test-Path -LiteralPath $outDir){throw 'Stop evidence directory already exists; inspect it instead of rerunning.'}
[void](New-Item -ItemType Directory -Path $outDir)
$utf8=New-Object System.Text.UTF8Encoding($false)
function Write-Receipt($name,$value){
    $destination=Join-Path $outDir $name
    if(Test-Path -LiteralPath $destination){throw "Refusing overwrite: $name"}
    [IO.File]::WriteAllText($destination,($value|ConvertTo-Json -Depth 12),$utf8)
}
function Add-Event($event,$detail){
    $line=[ordered]@{time=(Get-Date).ToString('o');event=$event;detail=$detail}|ConvertTo-Json -Compress -Depth 8
    [IO.File]::AppendAllText((Join-Path $outDir 'stop_execution.jsonl'),$line+"`n",$utf8)
}
function Copy-Evidence($phase){
    $dest=Join-Path $outDir $phase
    [void](New-Item -ItemType Directory -Path $dest)
    foreach($rel in @('execution.jsonl','background_4.stdout','background_4.stderr','background_4_pid.json','tail_return.json','numeric_stages_complete.json','patients/carotid_10/M2_receipt.json')){
        $src=Join-Path $runDir $rel
        if(Test-Path -LiteralPath $src){Copy-Item -LiteralPath $src -Destination (Join-Path $dest ($rel.Replace('/','__'))) -ErrorAction Stop}
    }
}
function File-Fingerprint($rel){
    $p=Join-Path $projectRoot $rel
    [ordered]@{path=$rel;bytes=(Get-Item -LiteralPath $p).Length;sha256=(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLowerInvariant()}
}
Add-Event 'USER_AUTHORIZED_STOP_ONLY' 'Verify original process identity, stop and preserve evidence; no rerun and no remaining analysis execution.'
if($EvidenceName -eq 'authorized_stop01_attempt02'){
    Add-Event 'TIMESTAMP_PARSING_REPAIR' 'Previous diagnostic gate sent no signal: ConvertFrom-Json produced DateTime; Parse(string coercion) lost fractional seconds. Direct DateTimeOffset cast preserves original precision; identity tolerances unchanged. Prior attempt preserved.'
}
$protected=@('PROJECT_CURRENT.md','STATUS.md','reports/tasks/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_executor_task_v1a.md','reports/tasks/HUMAN-GSE253902-RNA-ADT-COMPETING-PHENOTYPE-01_program_specification_v1a.json','scripts/atlas/HUMAN_GSE253902_RNA_ADT_execute_v1a.R','scripts/atlas/HUMAN_GSE253902_RNA_ADT_resume_v1a.py','scripts/atlas/HUMAN_GSE253902_RNA_ADT_tail_v1a.py')
$pre=@($protected|ForEach-Object {File-Fingerprint $_})
Write-Receipt 'protected_pre.json' $pre
Copy-Item -LiteralPath (Join-Path $projectRoot 'PROJECT_CURRENT.md') -Destination (Join-Path $outDir 'PROJECT_CURRENT.before.md')
Copy-Evidence 'before'
$expected=Get-Content -LiteralPath (Join-Path $runDir 'diagnostics/longrun01/final_observation.json') -Raw|ConvertFrom-Json
try{
    if(Test-Path -LiteralPath (Join-Path $runDir 'patients/carotid_10/M2_receipt.json')){throw 'M2 receipt appeared; do not stop a potentially completed model.'}
    $live=Get-CimInstance Win32_Process -Filter 'ProcessId=26716'
    if(!$live){throw 'Original PID no longer present; no signal sent.'}
    $expectedDate=[DateTimeOffset]$expected.process.creation_date
    if($live.CommandLine -cne $expected.process.command -or $live.ParentProcessId -ne 42440 -or
        [Math]::Abs(($live.CreationDate.ToUniversalTime()-$expectedDate.UtcDateTime).TotalMilliseconds) -gt 1){throw 'Original PID identity does not match command/creation/parent.'}
    $originalProcess=Get-Process -Id 26716
    # Hold an OS process handle before termination, avoiding a PID-only later kill.
    $heldHandle=$originalProcess.Handle
    if([Math]::Abs(($originalProcess.StartTime.ToUniversalTime()-$expectedDate.UtcDateTime).TotalMilliseconds) -gt 2){throw 'Handle start-time mismatch.'}
    Write-Receipt 'process_before.json' ([ordered]@{captured_at=(Get-Date).ToString('o');pid=$live.ProcessId;parent_pid=$live.ParentProcessId;creation_date=$live.CreationDate.ToString('o');command=$live.CommandLine;cpu_seconds=$originalProcess.CPU;working_set_bytes=$originalProcess.WorkingSet64;identity_verified=$true;handle_acquired=$true})
    $again=Get-CimInstance Win32_Process -Filter 'ProcessId=26716'
    if(!$again -or $again.CommandLine -cne $live.CommandLine -or $again.CreationDate -ne $live.CreationDate){throw 'Identity changed immediately before stop.'}
    if(Test-Path -LiteralPath (Join-Path $runDir 'patients/carotid_10/M2_receipt.json')){throw 'M2 receipt appeared immediately before stop; no signal sent.'}
    Add-Event 'TERMINATE_VERIFIED_ORIGINAL_R_ONLY' ([ordered]@{pid=26716;creation_date=$live.CreationDate.ToString('o');user_authorized=$true;process_tree_kill=$false})
    $stoppedAt=(Get-Date).ToString('o')
    $originalProcess.Kill()
    if(!$originalProcess.WaitForExit(10000)){throw 'Termination not confirmed within 10 seconds.'}
    $osExit=$originalProcess.ExitCode
    Add-Event 'ORIGINAL_R_EXIT_CONFIRMED' ([ordered]@{pid=26716;exit_code=$osExit})
    # Existing wrapper/tail may exit themselves; never restart or manually kill them.
    $deadline=(Get-Date).AddSeconds(35)
    do{
        $wrapperLive=Get-CimInstance Win32_Process -Filter 'ProcessId=42440'
        $tailLive=Get-CimInstance Win32_Process -Filter 'ProcessId=27564'
        if(!$wrapperLive -and !$tailLive){break}
        Start-Sleep -Seconds 1
    }while((Get-Date) -lt $deadline)
    Copy-Evidence 'after'
    $exitEvents=@(Get-Content -LiteralPath (Join-Path $runDir 'execution.jsonl') | ForEach-Object {$_|ConvertFrom-Json} | Where-Object {$_.event -eq 'EXIT' -and $_.stage -eq 'background' -and ($_.args -join ',') -eq '4'})
    $tailReceiptPath=Join-Path $runDir 'tail_return.json'
    $tailReceipt=if(Test-Path -LiteralPath $tailReceiptPath){Get-Content -LiteralPath $tailReceiptPath -Raw|ConvertFrom-Json}else{$null}
    $post=@($protected|ForEach-Object {File-Fingerprint $_})
    Write-Receipt 'protected_post.json' $post
    $unchanged=@(for($idx=0;$idx -lt $pre.Count;$idx++){[ordered]@{path=$pre[$idx].path;pre_sha256=$pre[$idx].sha256;post_sha256=$post[$idx].sha256;unchanged=($pre[$idx].sha256 -eq $post[$idx].sha256)}})
    Write-Receipt 'protected_closure.json' $unchanged
    $newStages=@(Get-Content -LiteralPath (Join-Path $runDir 'execution.jsonl') | ForEach-Object {$_|ConvertFrom-Json} | Where-Object {$_.event -eq 'START' -and [DateTimeOffset]::Parse($_.time) -ge [DateTimeOffset]::Parse($stoppedAt)})
    $receipt=[ordered]@{status='USER_AUTHORIZED_STOP_CONFIRMED';stopped_at=$stoppedAt;captured_at=(Get-Date).ToString('o');patient='carotid_10';pid=26716;creation_date=$live.CreationDate.ToString('o');command=$live.CommandLine;identity_verified=$true;os_exit_code=$osExit;wrapper_exit_events=$exitEvents;model_process_present=[bool](Get-CimInstance Win32_Process -Filter 'ProcessId=26716');wrapper_process_present=[bool]$wrapperLive;tail_process_present=[bool]$tailLive;tail_return=$tailReceipt;M2_receipt_exists=(Test-Path -LiteralPath (Join-Path $runDir 'patients/carotid_10/M2_receipt.json'));numeric_complete_exists=(Test-Path -LiteralPath (Join-Path $runDir 'numeric_stages_complete.json'));new_analysis_starts_after_stop=$newStages;protected_files_unchanged=(@($unchanged|Where-Object {!$_.unchanged}).Count -eq 0);scientific_status='BACKGROUND_MODEL_NOT_COMPLETED / NOT_BIOLOGICAL_NEGATIVE';model_restarted=$false;remaining_analysis_executed=$false}
    Write-Receipt 'stop_receipt.json' $receipt
    Add-Event 'STOP_TASK_COMPLETE' ([ordered]@{remaining_analysis_executed=$false;model_restarted=$false;scientific_parameters_changed=$false})
    $receipt|ConvertTo-Json -Depth 8
}catch{
    Add-Event 'STOP_TASK_RETURN' $_.Exception.Message
    Write-Receipt 'stop_error.json' ([ordered]@{time=(Get-Date).ToString('o');error=$_.Exception.Message;no_rerun=$true})
    throw
}
