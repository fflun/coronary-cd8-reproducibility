$ErrorActionPreference='Stop'
$root='C:/Users/CYZ20/Documents/单细胞测序'
$task='HUMAN-GSE314596-ICM-NICM-STATE-COMPARISON-01'
$book="reports/tasks/${task}_executor_task_v1.md"
$design="$root/results/HUMAN_GSE314596_ICM_NICM_STATE_COMPARISON_01_v1/design"
if(Test-Path $design){throw 'Design directory exists; no overwrite'}
New-Item -ItemType Directory -Path $design | Out-Null
Copy-Item -LiteralPath "$root/PROJECT_CURRENT.md" -Destination "$design/PROJECT_CURRENT.before.md"
$files=@(
 'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_cell_metadata.csv',
 'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_sample_manifest.csv',
 'results/tables/atlas_CD8_metadata_gate01_reviewed_v1_donor_manifest.csv',
 'results/tables/GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv',
 'results/tables/GSE314596_26sample_clinical_recheck_20261010_group_readiness.csv',
 'results/tables/GSE314596_26sample_approximate_link_overlay_20261010.csv',
 'results/tables/atlas_CD8_state01_cell_program_scores.csv',
 'results/tables/atlas_CD8_B1_function01_program_definitions.csv',
 'results/tables/atlas_CD8_only_reviewed_partition_v1.csv',
 'results/tables/atlas_CD8_B1_match_tr1_candidate_reference_membership.csv',
 'results/tables/atlas_CD8_B1_match_tr1_program_unit_effects.csv',
 'results/tables/atlas_CD8_B1_match_tr1_failing_strata_v1_vs_tr1.csv',
 'results/tables/atlas_CD8_B1_function01_program_unit_effects.csv',
 'reports/GSE314596_26sample_clinical_recheck_20261010.md',
 'reports/GSE314596_approximate_link_overlay_20261010.md',
 'reports/GSE314596_sample37_sample47_recheck_20261010.md',
 'results/GSE314596_sample20_source_recheck_20261010/initial_global_annotate.Rmd',
 'results/GSE314596_sample20_source_recheck_20261010/initial_mergeFiles.Rmd',
 'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv'
)
$records=@($files | ForEach-Object {
 $p=Join-Path $root $_
 [pscustomobject]@{path=$_;bytes=(Get-Item -LiteralPath $p).Length;sha256=(Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash.ToLower()}
})
$freeze=[ordered]@{task=$task;status='DESIGN_FROZEN_NOT_STARTED';recorded_utc=(Get-Date).ToUniversalTime().ToString('o');taskbook=$book;taskbook_sha256=(Get-FileHash "$root/$book" -Algorithm SHA256).Hash.ToLower();inputs=$records;administrative_before_sha256=(Get-FileHash "$design/PROJECT_CURRENT.before.md" -Algorithm SHA256).Hash.ToLower();STATUS_preserved_sha256=(Get-FileHash "$root/STATUS.md" -Algorithm SHA256).Hash.ToLower();scientific_execution=$false;expression_read=$false;server_contact=$false;current_independence_level='WORKING_SAMPLE_DESCRIPTIVE';patient_inference_authorized=$false}
$freeze | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath "$root/results/tables/${task}_design_freeze_v1.json" -Encoding UTF8
$freeze.taskbook_sha256
"Inputs frozen: $($records.Count); no comparisons computed"
