# Administrative design freeze only. No biological data parsing or scientific computation.
$ErrorActionPreference = 'Stop'
$projectRoot = 'C:/Users/CYZ20/Documents/单细胞测序'
$taskPath = Join-Path $projectRoot 'reports/tasks/HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_executor_task.md'
$outputPath = Join-Path $projectRoot 'reports/tasks/HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01_freeze_v1.json'
if (Test-Path -LiteralPath $outputPath) { throw 'Freeze already exists; no overwrite allowed.' }
$relativePaths = @(
 'results/CD8_SNN10_EXISTING_CODETECTION_20261021/by_sample_group.csv',
 'results/HUMAN_GSE314596_CLINICAL_01_v1/inputs/clinical.csv',
 'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/eligibility_and_coverage.csv',
 'results/HUMAN_GSE314596_SNN10_CLINICAL_CONTEXT_01_v1/tables/depth_by_donor_group.csv',
 'results/tables/atlas_CD8_state01_marker_program_dictionary.csv',
 'results/tables/atlas_CD8_state01_cell_program_scores.csv',
 'results/CD8_SNN10_EXISTING_CODETECTION_20261021/receipt.json',
 'results/CD8_SNN10_EXISTING_CODETECTION_20261021/output_manifest.csv',
 'reports/HUMAN-CD8-SNN10-EXISTING-FUNCTION-EVIDENCE-20261021.md',
 'reports/HUMAN-GSE314596-SNN10-CLINICAL-CONTEXT-01_controller_acceptance.md'
)
$inputPaths = @($relativePaths | ForEach-Object { Join-Path $projectRoot $_ })
$inputPaths += 'C:/Users/CYZ20/Documents/Codex/2026-10-11/task/review_snapshot_20261011_v4/repair/output/annotation_v2/cell_context.csv'
function Get-FileRecord([string]$FilePath) {
 $f = Get-Item -LiteralPath $FilePath
 return [ordered]@{path=$f.FullName; bytes=$f.Length; sha256=(Get-FileHash -LiteralPath $FilePath -Algorithm SHA256).Hash.ToLowerInvariant()}
}
$record = [ordered]@{
 task='HUMAN-GSE314596-SNN10-WITHIN-DONOR-FUNCTION-01'
 version='design_v1'
 status='DESIGN FROZEN / NOT AUTHORIZED FOR EXECUTION'
 frozen_at=(Get-Date).ToString('o')
 authorization='User authorized design and freeze only; no scientific execution.'
 taskbook=(Get-FileRecord $taskPath)
 inputs=@($inputPaths | ForEach-Object { Get-FileRecord $_ })
 administrative_freeze_script=(Get-FileRecord $PSCommandPath)
 fixed_scope=[ordered]@{dataset='GSE314596'; comparisons=@('10-6','10-0','10-3'); programs=@('memory_preserving_candidate','GZMK_transitional','cytotoxic_terminal'); main_cells_each=5; sensitivity_cells_each=3; main_expected_donors=14; sensitivity_expected_donors=18; paired_tests=9; correction='Holm n=9'; primary_LOO_expected_rows=126; sample37='RETAINED'; new_scores=$false; disease_tests=$false; HLAII_reanalysis=$false}
 existing_overall_effects_seen_before_design=$true
 interpretation='Exploratory within-donor RNA description; no Tpex certification or equivalence claim'
 scientific_execution_started=$false
}
$record | ConvertTo-Json -Depth 8 | Out-File -LiteralPath $outputPath -Encoding utf8
$loaded=Get-Content -LiteralPath $outputPath -Raw -Encoding utf8 | ConvertFrom-Json
foreach($item in @($loaded.taskbook)+@($loaded.inputs)+@($loaded.administrative_freeze_script)) {
 if ((Get-Item -LiteralPath $item.path).Length -ne $item.bytes -or (Get-FileHash -LiteralPath $item.path -Algorithm SHA256).Hash.ToLowerInvariant() -ne $item.sha256) { throw "Freeze verification mismatch: $($item.path)" }
}
[pscustomobject]@{status=$loaded.status; taskbook_sha256=$loaded.taskbook.sha256; protected_inputs=$loaded.inputs.Count; freeze_sha256=(Get-FileHash -LiteralPath $outputPath -Algorithm SHA256).Hash.ToLowerInvariant(); science_started=$false} | ConvertTo-Json
