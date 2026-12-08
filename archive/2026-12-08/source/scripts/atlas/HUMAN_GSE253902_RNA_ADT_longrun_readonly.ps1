param([int]$TargetProcessId=26716)
$ErrorActionPreference='Stop'
$projectRoot=Split-Path (Split-Path $PSScriptRoot -Parent) -Parent
Set-Location -LiteralPath $projectRoot
$diagRoot=Join-Path $projectRoot 'results/HUMAN_GSE253902_RNA_ADT_COMPETING_PHENOTYPE_01_v1/run01/resume01/diagnostics/longrun01'
New-Item -ItemType Directory -Path $diagRoot -ErrorAction Stop | Out-Null
$samples=@()
for($index=0;$index -lt 3;$index++) {
    $cim=Get-CimInstance Win32_Process -Filter "ProcessId=$TargetProcessId"
    if(-not $cim){throw 'Original process no longer present; no signal or restart issued'}
    if($cim.CommandLine -notmatch 'HUMAN_GSE253902_RNA_ADT_execute_v1a\.R background 4' -or $cim.CreationDate.ToString('yyyy-MM-ddTHH:mm:ss') -ne '2026-09-26T09:58:20') {throw 'Original process identity mismatch'}
    $p=Get-Process -Id $TargetProcessId
    $threads=@($p.Threads | ForEach-Object { [pscustomobject]@{id=$_.Id;state=$_.ThreadState.ToString();cpu_seconds=$_.TotalProcessorTime.TotalSeconds} })
    $sample=[pscustomobject]@{captured_at=(Get-Date).ToString('o');pid=$TargetProcessId;parent_pid=$cim.ParentProcessId;creation_date=$cim.CreationDate.ToString('o');command=$cim.CommandLine;cpu_seconds=$p.CPU;working_set_bytes=$p.WorkingSet64;private_memory_bytes=$p.PrivateMemorySize64;read_operations=$cim.ReadOperationCount;write_operations=$cim.WriteOperationCount;read_bytes=$cim.ReadTransferCount;write_bytes=$cim.WriteTransferCount;page_faults=$cim.PageFaults;threads=$threads}
    $samples+=$sample
    $sample | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $diagRoot "process_sample_$index.json") -Encoding utf8
    if($index -lt 2){Start-Sleep -Seconds 15}
}
$first=$samples[0];$last=$samples[-1]
$wall=([datetimeoffset]$last.captured_at-[datetimeoffset]$first.captured_at).TotalSeconds
$summary=[pscustomobject]@{scope='READ_ONLY_EXISTING_PROCESS_COUNTERS_NO_ATTACH_NO_SIGNAL';samples=$samples.Count;wall_seconds=$wall;cpu_delta_seconds=($last.cpu_seconds-$first.cpu_seconds);one_core_equivalent=(($last.cpu_seconds-$first.cpu_seconds)/$wall);read_bytes_delta=([long]$last.read_bytes-[long]$first.read_bytes);write_bytes_delta=([long]$last.write_bytes-[long]$first.write_bytes);page_fault_delta=([long]$last.page_faults-[long]$first.page_faults);page_fault_kind='NOT_SEPARATED_HARD_VS_SOFT';model_restarted=$false;model_modified=$false;process_signaled=$false;debugger_attached=$false}
$summary | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $diagRoot 'counter_summary.json') -Encoding utf8
$os=Get-CimInstance Win32_OperatingSystem
[pscustomobject]@{captured_at=(Get-Date).ToString('o');total_physical_KiB=$os.TotalVisibleMemorySize;free_physical_KiB=$os.FreePhysicalMemory;free_virtual_KiB=$os.FreeVirtualMemory} | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $diagRoot 'system_memory.json') -Encoding utf8
$summary | ConvertTo-Json
