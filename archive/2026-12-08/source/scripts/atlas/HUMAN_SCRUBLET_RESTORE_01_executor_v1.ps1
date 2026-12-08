# Preflight-only RETURN evidence. No scientific branch, RDS, SSH, or input writes.
$ErrorActionPreference = 'Stop'
$taskRoot = [IO.Path]::GetFullPath((Join-Path $PSScriptRoot '../..'))
Set-Location -LiteralPath $taskRoot
$out = Join-Path $taskRoot 'results/HUMAN_SCRUBLET_RESTORE_01_v1/run01'
if (Test-Path -LiteralPath $out) { throw 'Output exists; refuse overwrite or implicit resume.' }
$freezePath = 'results/tables/HUMAN-SCRUBLET-RESTORE-01_task_freeze_v1.json'
$freeze = Get-Content -LiteralPath $freezePath -Raw | ConvertFrom-Json
function Fingerprint($p) {
    if ([IO.Path]::GetExtension($p) -ieq '.rds') { throw 'RDS access forbidden' }
    $item = Get-Item -LiteralPath $p
    [pscustomobject]@{path=$p; bytes=$item.Length; sha256=(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLower()}
}
function Json($object, $name) {
    $object | ConvertTo-Json -Depth 20 | Set-Content -LiteralPath (Join-Path $out $name) -Encoding utf8
}
$pre = @(foreach ($i in $freeze.inputs) {
    $a=Fingerprint $i.path
    [pscustomobject]@{path=$i.path; expected_bytes=$i.bytes; expected_sha256=$i.sha256; bytes=$a.bytes; sha256=$a.sha256; pass=($i.bytes -eq $a.bytes -and $i.sha256 -eq $a.sha256)}
})
if (@($pre | Where-Object {-not $_.pass}).Count) { throw 'Frozen input mismatch; no task output created.' }
$active = @(Get-CimInstance Win32_Process | Where-Object {$_.Name -match '^(python|Rscript|Rterm).*'} | Select-Object ProcessId,Name)
if ($active.Count) { throw 'Python/R process exists; report before starting.' }
New-Item -ItemType Directory -Path $out | Out-Null
foreach ($d in @('logs','tables','figures')) { New-Item -ItemType Directory -Path (Join-Path $out $d) | Out-Null }
$start=[DateTime]::UtcNow.ToString('o')
Json $pre 'logs/input_pre.json'
Json (Fingerprint $freezePath) 'logs/task_freeze_binding.json'
Json ([pscustomobject]@{utc=$start; process_id=$PID; shell=$PSVersionTable.PSVersion.ToString(); workers=1; internal_threads=1; memory_budget_gib=4; existing_python_r_processes=$active; output_existed_before=$false; RDS_reads=0; SSH_calls=0; scoring_runs=0; matching_runs=0}) 'logs/start_receipt.json'
$base='results/HUMAN_CD8_BIOLOGY_01_v1/run05_retry01/tables'
$view='GSE314596_scrublet_le_0_2'
$rows=Import-Csv -LiteralPath "$base/all_unit_effects.csv"
$viewRows=@($rows | Where-Object view -eq $view)
$keyFields=@('view','contrast','dataset','unit_id','unit_level','feature')
$groups=@($viewRows | Group-Object contrast)
$audit=@(foreach ($g in $groups) {
    $features=@($g.Group.feature | Sort-Object -Unique)
    $unitKeys=@($g.Group | ForEach-Object { "$($_.dataset)::$($_.unit_id)::$($_.unit_level)" } | Sort-Object -Unique)
    $primaryFeatures=@($rows | Where-Object { $_.view -eq 'primary' -and $_.contrast -eq $g.Name } | Select-Object -ExpandProperty feature | Sort-Object -Unique)
    [pscustomobject]@{contrast=$g.Name; view=$view; rows=$g.Count; unit_keys=$unitKeys.Count; features=$features; feature_count=$features.Count; primary_feature_count=$primaryFeatures.Count; absent_primary_features=@($primaryFeatures | Where-Object {$_ -notin $features}); task_required_features= $(if($g.Name -eq 'B1_fixed_1to5'){13}else{25}); implied_new_keys= $(if($g.Name -eq 'B1_fixed_1to5'){0}else{$unitKeys.Count*(25-$features.Count)})}
})
$duplicateKeys=@($viewRows | Group-Object -Property $keyFields | Where-Object Count -gt 1)
if ($duplicateKeys.Count) { throw 'Unexpected duplicate key conflict; preserve preflight outputs.' }
Json ([pscustomobject]@{table="$base/all_unit_effects.csv"; columns=@($rows[0].PSObject.Properties.Name); key_fields=$keyFields; duplicate_keys=$duplicateKeys.Count; contrasts=$audit}) 'tables/feature_contract_audit.json'
$source='scripts/atlas/HUMAN_CD8_BIOLOGY_01_run05_ir1_science_v2.R'
$sourceLines=Get-Content -LiteralPath $source
$snippets=@(189,200,213,224,229,230,231 | ForEach-Object {[pscustomobject]@{path=$source;line=$_;text=$sourceLines[$_-1]}})
Json $snippets 'logs/frozen_method_evidence.json'
$conflict=@($audit | Where-Object {$_.contrast -in @('N','M','A') -and $_.feature_count -ne $_.task_required_features})
if ($conflict.Count -ne 3) { throw 'Expected contract conflict not reproduced; do not infer RETURN.' }
Json ([pscustomobject]@{status='RETURN / INPUT OR IMPLEMENTATION CONFLICT'; issue='F1_25_REQUIRED_VS_EXISTING_13_AND_REPLACE_KEYS_ONLY'; affected_contrasts=@('N','M','A'); extra_key_rows_if_25=($conflict | Measure-Object implied_new_keys -Sum).Sum; M0_score_repair='NOT_EXECUTED'; M0_adapter_tests='NOT_EXECUTED'; M1='NOT_EXECUTED'; M2='NOT_EXECUTED'; reason='Task section 4 requires F1 25 features and replacement-only keys, but frozen original sensitivity implementation and table have 13 features. No executor choice made.'; RDS_reads=0; SSH_calls=0; scientific_results_written=0; input_changes=0}) 'logs/return_receipt.json'
$post=@(foreach ($p in $pre) {$a=Fingerprint $p.path; [pscustomobject]@{path=$p.path; pre_bytes=$p.bytes; post_bytes=$a.bytes; pre_sha256=$p.sha256; post_sha256=$a.sha256; pass=($p.bytes -eq $a.bytes -and $p.sha256 -eq $a.sha256)}})
Json $post 'logs/input_pre_post.json'
if (@($post | Where-Object {-not $_.pass}).Count) { throw 'Input integrity changed during audit.' }
$end=[DateTime]::UtcNow.ToString('o')
Json ([pscustomobject]@{start_utc=$start; end_utc=$end; status='SEALED_RETURN'; input_pre_pass=$pre.Count; input_post_pass=$post.Count; maximum_observed_rss_bytes=(Get-Process -Id $PID).PeakWorkingSet64; RDS_reads=0; SSH_calls=0; events=@('Read frozen task and provenance','Verified 87 inputs and absence of output/process','Read original feature dispatch and saved view rows','Confirmed 13 versus 25 replacement-key conflict','Stopped before repair and numeric branches','Rechecked all frozen inputs unchanged')}) 'logs/sealed_execution_log.json'
$required=@('logs/input_pre.json','logs/task_freeze_binding.json','logs/start_receipt.json','tables/feature_contract_audit.json','logs/frozen_method_evidence.json','logs/return_receipt.json','logs/input_pre_post.json','logs/sealed_execution_log.json')
$files=@($required | ForEach-Object { (Join-Path $out $_) }) + @($PSCommandPath,(Join-Path $taskRoot 'reports/HUMAN-SCRUBLET-RESTORE-01_executor_evidence_v1.md'))
$manifest=@(foreach($p in $files) { $relative=[IO.Path]::GetRelativePath($taskRoot,$p).Replace('\','/'); Fingerprint $relative })
if (@($manifest.path | Sort-Object -Unique).Count -ne $files.Count) { throw 'Manifest duplicate path' }
Json ([pscustomobject]@{task=$freeze.task_id; package_type='RETURN_PREFLIGHT_ONLY_NOT_REPAIRED_EVIDENCE'; required_artifacts=$manifest; manifest_self_reference=$false}) 'logs/output_manifest.json'
Write-Output "RETURN preserved: $out; $($pre.Count)/$($post.Count) frozen inputs verified; $($manifest.Count) required artifacts."
