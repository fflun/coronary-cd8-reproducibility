$ErrorActionPreference = 'Stop'
$taskRoot = 'results/HUMAN_GSE260657_OUTSIDE456_OMISSION_CHECK_01_v1'
$routeRows = @(Import-Csv "$taskRoot/outside7234_route_table.csv")
$reviewRows = @(Import-Csv "$taskRoot/review_labels_locked.csv")
$coverageRows = @(Import-Csv "$taskRoot/patient_shadow_coverage.csv")
$protectedRows = @(Get-Content "$taskRoot/input_freeze.json" -Raw | ConvertFrom-Json)
$parentManifest = @(Import-Csv 'results/HUMAN_GSE260657_FULL_TRANSCRIPTOME_LINEAGE_REVIEW_01_v1/output_manifest.csv')
$checks = @()
function Add-Check($name, $condition, $detail) {
    $script:checks += [pscustomobject]@{check=$name;pass=[bool]$condition;detail=$detail}
    if (-not $condition) { throw "QA failure: $name" }
}
Add-Check 'outside_unique_closure' ($routeRows.Count -eq 7234 -and @($routeRows.blind_id|Select-Object -Unique).Count -eq 7234) '7234 unique'
Add-Check 'review_unique_closure' ($reviewRows.Count -eq 571 -and @($reviewRows.blind_id|Select-Object -Unique).Count -eq 571) '571 unique'
$oldIds = @(Import-Csv 'results/HUMAN_GSE260657_FULL_TRANSCRIPTOME_LINEAGE_REVIEW_01_v1/blinded_review_labels_locked.csv').blind_id
Add-Check 'disjoint_old456' (@($routeRows|Where-Object {$_.blind_id -in $oldIds}).Count -eq 0) 'No old456 in outside'
$newCD8 = @($reviewRows|Where-Object {$_.review_category -in @('T_CD8_SUPPORTED','T_CD8_COMPATIBLE_UNRESOLVED_SUBTYPE')})
Add-Check 'new_cd8_proposals' ($newCD8.Count -eq 0) '0 supported / 0 compatible'
$bad = @($protectedRows|Where-Object {(Get-FileHash -LiteralPath $_.path -Algorithm SHA256).Hash.ToLower() -ne $_.sha256 -or (Get-Item -LiteralPath $_.path).Length -ne $_.bytes})
Add-Check 'task_inputs_unchanged' ($bad.Count -eq 0) "$($protectedRows.Count) matched"
$badParent = @($parentManifest|Where-Object {(Get-FileHash -LiteralPath $_.path -Algorithm SHA256).Hash.ToLower() -ne $_.sha256 -or (Get-Item -LiteralPath $_.path).Length -ne [long]$_.bytes})
Add-Check 'parent_artifacts_unchanged' ($badParent.Count -eq 0) "$($parentManifest.Count) matched"
foreach ($tier in @('supported','supported_plus_compatible')) {
    $rr = @($coverageRows|Where-Object {$_.version -eq 'shadow_after' -and $_.tier -eq $tier})
    $expectedN = if($tier -eq 'supported'){50}else{73}
    $expectedPatients = if($tier -eq 'supported'){5}else{6}
    $expected5 = if($tier -eq 'supported'){0}else{1}
    Add-Check "$tier-total" (($rr|Measure-Object -Property n -Sum).Sum -eq $expectedN) "n=$expectedN"
    Add-Check "$tier-patients" (@($rr|Where-Object {[int]$_.n -gt 0}).Count -eq $expectedPatients) "patients=$expectedPatients"
    Add-Check "$tier-coverage5" (@($rr|Where-Object {[int]$_.memory_only -ge 5 -and [int]$_.cytotoxic_only -ge 5}).Count -eq $expected5) "both>=5=$expected5"
    Add-Check "$tier-coverage3" (@($rr|Where-Object {[int]$_.memory_only -ge 3 -and [int]$_.cytotoxic_only -ge 3}).Count -eq 1) 'both>=3=1'
}
$checks | ConvertTo-Json -Depth 4
