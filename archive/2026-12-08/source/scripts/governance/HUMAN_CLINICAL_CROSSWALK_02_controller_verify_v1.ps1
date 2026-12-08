$ErrorActionPreference='Stop'
$root=(Get-Location).Path
$base=Join-Path $root 'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01'
$manifest=Get-Content -LiteralPath (Join-Path $base 'output_manifest.json') -Raw -Encoding UTF8|ConvertFrom-Json
$checks=[System.Collections.Generic.List[object]]::new()
function Add-Check([string]$label,$actual,$expected) {
 $a=ConvertTo-Json -InputObject $actual -Compress -Depth 8
 $e=ConvertTo-Json -InputObject $expected -Compress -Depth 8
 $ok=$a -ceq $e
 $checks.Add([PSCustomObject]@{check=$label;actual=$actual;expected=$expected;pass=$ok})
 if(-not $ok){throw "Verification failed: $label; actual=$a expected=$e"}
}
Add-Check 'Manifest expected hash' (Get-FileHash -LiteralPath (Join-Path $base 'output_manifest.json') -Algorithm SHA256).Hash.ToLowerInvariant() '6806722e59737fb64fd32eb69b2ff0a036e574030c54547a7ba984ce165f0de8'
Add-Check 'Manifest unique paths' @($manifest.files.path|Sort-Object -Unique).Count 24
foreach($f in $manifest.files){$p=Join-Path $root $f.path;Add-Check ('Artifact '+$f.path) @((Get-Item -LiteralPath $p).Length,(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLowerInvariant()) @([long]$f.bytes,$f.sha256)}
$inputs=Get-Content -LiteralPath (Join-Path $base 'logs/input_pre_post.json') -Raw -Encoding UTF8|ConvertFrom-Json
foreach($f in $inputs){if((Split-Path $f.path -Leaf) -notin @('PROJECT_CURRENT.md','AGENTS.md')){Add-Check ('Preserved input '+$f.path) (Get-FileHash -LiteralPath $f.path -Algorithm SHA256).Hash.ToLowerInvariant() $f.sha256}}
$original='C:/Users/CYZ20/Downloads/NIHMS2195233-supplement-Supplemental_Table_1.csv'
$raw=@(Get-Content -LiteralPath $original -Encoding UTF8|Select-Object -Skip 1|ConvertFrom-Csv)
$fields=@($raw[0].PSObject.Properties.Name)
$c=@(Import-Csv -LiteralPath (Join-Path $base 'tables/sample_clinical_crosswalk.csv') -Encoding UTF8)
$u=@(Import-Csv -LiteralPath (Join-Path $base 'tables/unmatched_clinical_rows.csv') -Encoding UTF8)
$s=@(Import-Csv -LiteralPath 'results/CD8_STATE_COMPARABILITY_01_v1/run01/final02/human/sample_comparability.csv' -Encoding UTF8|Where-Object dataset -EQ 'GSE314596')
Add-Check 'Clinical shape' @($raw.Count,$fields.Count,@($raw.Label|Sort-Object -Unique).Count) @(28,34,28)
Add-Check 'Object shape and source key closure' @($c.Count,@($c.sample_key|Sort-Object -Unique).Count,(@($c.sample_key|Sort-Object)-join '|')) @(26,26,(@($s.sample_key|Sort-Object)-join '|'))
foreach($row in $c){$prior=@($s|Where-Object sample_key -CEQ $row.sample_key);Add-Check ('CD8 source denominator '+$row.sample_key) $row.n_CD8 $prior[0].n_CD8}
Add-Check 'CD8 sum' ([int]($c|Measure-Object -Property n_CD8 -Sum).Sum) 13330
Add-Check 'Unmatched rows unique complete' @($u.Count,(@($u.Label|Sort-Object)-join '|')) @(28,(@($raw.Label|Sort-Object)-join '|'))
foreach($r in $raw){$dest=@($u|Where-Object Label -CEQ $r.Label);foreach($field in $fields){Add-Check ('Raw field preserved '+$r.Label+' '+$field) $dest[0].$field $r.$field}}
Add-Check 'No fabricated clinical or patient link' @($c|Where-Object { $_.clinical_Label_raw -ne 'NA' -or $_.patient_ID -ne 'NA' -or $_.independent_patient_count -ne 'NA' -or $_.sample_lesion_grade -ne 'NA'}).Count 0
$geo=@()
$acc=$null
foreach($line in (Get-Content -LiteralPath 'results/HUMAN_CLINICAL_METADATA_TRACE_01_v1/run01/sources/S02.payload' -Encoding UTF8)){
 if($line.StartsWith('^SAMPLE = ')){$acc=$line.Substring(10).Trim()}
 if($line.StartsWith('!Sample_title = ')){ $parts=$line.Substring(16).Split(',')|ForEach-Object {$_.Trim()};$geo+= [PSCustomObject]@{GSM=$acc;sample=$parts[1];modality=$parts[2]} }
}
Add-Check 'GEO record and named sample counts' @($geo.Count,@($geo.sample|Sort-Object -Unique).Count) @(58,29)
foreach($r in $c){foreach($mod in @('GEX','ADT')){$g=@($geo|Where-Object {$_.sample -ceq $r.object_working_ID_raw -and $_.modality -ceq $mod});$want=if($g.Count -eq 0){'UNRESOLVED'}else{$g[0].GSM};Add-Check ('GEO link '+$r.object_working_ID_raw+' '+$mod) $r.('GEO_'+$mod+'_raw') $want}}
Add-Check 'Positive GEO-linked object samples' @($c|Where-Object GEO_match_status -EQ 'EXACT_SAMPLE_TITLE').Count 25
Add-Check 'Missing GEO sample' (@($c|Where-Object GEO_match_status -NE 'EXACT_SAMPLE_TITLE'|ForEach-Object object_working_ID_raw)-join '|') 'sample10'
$group=@(Import-Csv -LiteralPath (Join-Path $base 'tables/clinical_group_coverage.csv') -Encoding UTF8)
foreach($g in $group){Add-Check ('Clinical record group '+$g.field+' '+$g.raw_group) ([int]$g.clinical_label_records) @($raw|Where-Object {$_.$($g.field) -ceq $g.raw_group}).Count;Add-Check ('No clinical expression group manufactured '+$g.field+' '+$g.raw_group) @($g.independent_patients,$g.expression_coverage_n_CD8) @('NA','NA')}
$q=@(Import-Csv -LiteralPath (Join-Path $base 'tables/QC.csv') -Encoding UTF8)
Add-Check 'Executor QC summary' @($q.Count,@($q|Where-Object status -NE 'PASS').Count) @(96,0)
$log=@(Get-Content -LiteralPath (Join-Path $base 'logs/execution.jsonl') -Encoding UTF8|ForEach-Object {$_|ConvertFrom-Json})
Add-Check 'Network attempt count' @($log|Where-Object event -EQ 'NETWORK_START').Count 1
Add-Check 'Completed local execution receipt count' @($log|Where-Object event -EQ 'EXECUTION_COMPLETE').Count 1
[PSCustomObject]@{checked_at=(Get-Date).ToString('o');n_checks=$checks.Count;failures=@($checks|Where-Object pass -EQ $false).Count;checks=$checks;scope='Controller local metadata verification only; no expression analysis or network';manifest_sha256=(Get-FileHash -LiteralPath (Join-Path $base 'output_manifest.json') -Algorithm SHA256).Hash.ToLowerInvariant()}|ConvertTo-Json -Depth 10 -Compress

