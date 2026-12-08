$ErrorActionPreference='Stop'
$taskRoot='results/HUMAN_GSE328800_METADATA_EXTRACT_01'
$coverage=Import-Csv -LiteralPath "$taskRoot/tables/sample_clinical_and_coverage.csv"
$types=Import-Csv -LiteralPath "$taskRoot/tables/sample_author_cell_type_counts.csv"
$collisions=Import-Csv -LiteralPath "$taskRoot/tables/three_id_collision_metadata.csv"
if ($coverage.Count -ne 44) { throw 'Source coverage row count failed' }
if (($coverage | Measure-Object n_all -Sum).Sum -ne 126804) { throw 'Total metadata closure failed' }
if (($coverage | Measure-Object author_TNK_n -Sum).Sum -ne 1666) { throw 'TNK closure failed' }
if (($types | Measure-Object n -Sum).Sum -ne 126804) { throw 'Cell-type closure failed' }
if ($types.Count -ne 484 -or $collisions.Count -ne 3) { throw 'Output grain failed' }
if (($coverage | Where-Object {$_.author_CD8_n -ne 'NA' -or $_.memory_CD8_n -ne 'NA' -or $_.cytotoxic_CD8_n -ne 'NA' -or $_.clinical_group -ne 'NA'}).Count -gt 0) { throw 'Unsupported recoding detected' }
$statusHash=(Get-FileHash -LiteralPath STATUS.md -Algorithm SHA256).Hash
if ($statusHash -ne 'D674CC9062D7A67E02035B51B10FC66FB87BA70D2478DD5F7D89076CC3C0DEB0') { throw 'Historical STATUS changed' }
$rds="$taskRoot/input/GSE328800_coronary_RNA_annotated.rds"
$rdsHash=(Get-FileHash -LiteralPath $rds -Algorithm SHA256).Hash
if ($rdsHash -ne 'DA11F2D0F9FF9355F5AA5DC8358DE06155CAD1D9EC19A9780DF8C763AF23B5E5' -or (Get-Item -LiteralPath $rds).Length -ne 3712410859) { throw 'RDS integrity mismatch' }
@("$(Get-Date -Format o) COMPLETE metadata-only extraction and source mapping review",'Independent PowerShell arithmetic: PASS (44 sources / 126804 cells / 1666 TNK / 484 source-type rows / 3 collision rows).','Missing CD8/state/group fields remain NA: PASS.','Original RDS SHA256 unchanged: PASS. Historical STATUS unchanged: PASS.','No expression analysis, reannotation, scoring or clinical statistics executed.','Locale engineering correction documented in scope.md. Clinical/HF dictionary and patient independence unresolved.','Additional static source: author FMC_characterization.Rmd at fixed commit; successful small HTTPS retrieval; no HF dictionary found.','PROJECT_CURRENT administrative update only; pre-update copy retained.') | Out-File -LiteralPath "$taskRoot/logs/closeout.log" -Encoding utf8
$files=@(Get-ChildItem -LiteralPath $taskRoot -Recurse -File | Where-Object {$_.Name -ne 'output_manifest.csv'})
$files+=Get-Item -LiteralPath 'reports/HUMAN-GSE328800-METADATA-EXTRACT-01_completion.md','scripts/governance/GSE328800_metadata_download.ps1','scripts/governance/GSE328800_metadata_extract.R','scripts/governance/GSE328800_metadata_review.R','scripts/governance/GSE328800_metadata_closeout.ps1'
$rows=foreach($f in $files) {
  $hash=if($f.FullName -eq (Get-Item -LiteralPath $rds).FullName){$rdsHash}else{(Get-FileHash -LiteralPath $f.FullName -Algorithm SHA256).Hash}
  [pscustomobject]@{path=$f.FullName;bytes=$f.Length;sha256=$hash}
}
$rows | Export-Csv -LiteralPath "$taskRoot/output_manifest.csv" -NoTypeInformation -Encoding utf8
Write-Output "CLOSEOUT PASS; manifest rows=$($rows.Count)"
