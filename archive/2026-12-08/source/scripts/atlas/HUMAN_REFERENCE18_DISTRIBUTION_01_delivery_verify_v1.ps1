$ErrorActionPreference = 'Stop'
$verifyRoot = 'C:/Users/CYZ20/Documents/单细胞测序/results/HUMAN_REFERENCE18_DISTRIBUTION_01_v1/run01/delivery01'
$projectRoot = 'C:/Users/CYZ20/Documents/单细胞测序'
$m = Get-Content -LiteralPath "$verifyRoot/output_manifest.json" -Raw | ConvertFrom-Json
$bad = @($m.files | Where-Object {
    $p = Join-Path $verifyRoot $_.relative_path
    (Get-Item -LiteralPath $p).Length -ne $_.bytes -or (Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLower() -ne $_.sha256
})
if ($bad.Count) { throw 'Output manifest mismatch' }
$badExternal = @($m.external_dependencies | Where-Object {
    $p = Join-Path $projectRoot $_.relative_path
    (Get-Item -LiteralPath $p).Length -ne $_.bytes -or (Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLower() -ne $_.sha256
})
if ($badExternal.Count) { throw 'External accepted input changed' }
$sample = @(Import-Csv "$verifyRoot/tables/sample_distribution.csv")
$donor = @(Import-Csv "$verifyRoot/tables/donor_pool_distribution.csv")
$datasets = @(Import-Csv "$verifyRoot/tables/dataset_distribution.csv")
$conditions = @(Import-Csv "$verifyRoot/tables/condition_and_independent_unit_coverage.csv")
$provenance = @(Import-Csv "$verifyRoot/tables/reference18_provenance.csv")
$checks = @()
foreach ($entry in @(@{name='sample';data=$sample},@{name='donor';data=$donor},@{name='dataset';data=$datasets},@{name='condition';data=$conditions})) {
    $total = ($entry.data | Measure-Object n_CD8 -Sum).Sum
    $labels = ($entry.data | Measure-Object n_reference_label18 -Sum).Sum
    if ($total -ne 16323 -or $labels -ne 18) { throw "Totals mismatch: $($entry.name)" }
    foreach ($row in $entry.data) {
        if ([int]$row.n_CD8 -eq 0) {
            if ($row.label_CD8_proportion -ne 'NA') { throw 'Zero denominator not NA' }
        } elseif ([Math]::Abs([double]$row.label_CD8_proportion - [double]$row.n_reference_label18/[double]$row.n_CD8) -gt 1e-14) { throw 'Ratio mismatch' }
    }
    $checks += @{level=$entry.name;CD8=$total;labels=$labels;rows=$entry.data.Count;ratio_check='PASS'}
}
if ($provenance.Count -ne 18 -or @($provenance | Where-Object legacy_membership -ne neither).Count) { throw '18 provenance mismatch' }
$nonzero = @($sample | Where-Object { [int]$_.n_reference_label18 -gt 0 }).Count
$active = @($sample | Where-Object { [int]$_.n_CD8 -gt 0 }).Count
if ($nonzero -ne 13 -or $active -ne 49) { throw 'Sample coverage mismatch' }
$csvFiles = @(Get-ChildItem "$verifyRoot/tables" -Filter '*.csv')
foreach ($csvFile in $csvFiles) { $null = @(Import-Csv -LiteralPath $csvFile.FullName) }
$before = Get-Content "$verifyRoot/logs/input_pre.json" -Raw | ConvertFrom-Json
$after = Get-Content "$verifyRoot/logs/input_post.json" -Raw | ConvertFrom-Json
if ($before.Count -ne $after.Count) { throw 'Pre-post count mismatch' }
foreach ($row in $before) {
    if ((Get-FileHash -LiteralPath (Join-Path $projectRoot $row.relative_path) -Algorithm SHA256).Hash.ToLower() -ne $row.sha256) { throw 'Frozen input changed at independent validation' }
}
[pscustomobject]@{status='INDEPENDENT_LOCAL_DELIVERY_CHECK_PASS';files_hash_checked=$m.files.Count;external_hash_checked=$m.external_dependencies.Count;input_hash_checked=$before.Count;all_CSV_importable=$csvFiles.Count;positive_samples=$nonzero;active_samples=$active;checks=$checks} | ConvertTo-Json -Depth 5
