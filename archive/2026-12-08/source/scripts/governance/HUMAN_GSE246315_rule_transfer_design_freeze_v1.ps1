$ErrorActionPreference = 'Stop'
$root = (Resolve-Path (Join-Path $PSScriptRoot '../..')).Path
Set-Location $root
$task = 'HUMAN-GSE246315-FROZEN-RULE-TRANSFER-01'
$tab = 'results/tables'
$design = 'results/HUMAN_GSE246315_FROZEN_RULE_TRANSFER_01_v1/design'
$taskbook = "reports/tasks/${task}_executor_task_v1.md"
$freezePath = "$tab/${task}_design_freeze_v1.json"
if (Test-Path -LiteralPath $freezePath) { throw 'Design already frozen; no overwrite.' }
New-Item -ItemType Directory -Path $design -Force | Out-Null
$utf8 = [System.Text.UTF8Encoding]::new($false)
function Write-Json($value, $path) {
    [IO.File]::WriteAllText((Join-Path $root $path), (($value | ConvertTo-Json -Depth 15) + "`n"), $utf8)
}
function Record-File($path, $role) {
    $f = Get-Item -LiteralPath $path
    [pscustomobject]@{path=$path.Replace('\','/'); role=$role; bytes=$f.Length; sha256=(Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLower(); verification='CURRENT_LOCAL_HASH'}
}
$start = (Get-Date).ToUniversalTime().ToString('o')
$statusBefore = (Get-FileHash STATUS.md -Algorithm SHA256).Hash
Copy-Item -LiteralPath PROJECT_CURRENT.md -Destination "$design/PROJECT_CURRENT.md.before"
Copy-Item -LiteralPath STATUS.md -Destination "$design/STATUS.md.before"
$inputs = @(
'scripts/atlas/HUMAN_GSE253903_PhaseCD_v1.py',
'reports/tasks/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_executor_task_v1.md',
'reports/tasks/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_executor_task_v1.md',
'reports/HUMAN-CD8-EXISTING-COHORT-REPLICATION-READINESS-20261011_v1.md',
'reports/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_integrated_report_v1.md',
'reports/HUMAN-GSE246315-MODULE-VALIDATION-01_controller_acceptance_v1.md',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_CD8_core_reviewed_v1.csv',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_cell_annotations_reviewed_v1.csv',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseB_reviewed_v1_freeze.json',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_core_cell_scores_and_layers.csv.gz',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_gene_standardization_baseline.csv',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_prespecified_quantile_thresholds.csv',
'results/tables/HUMAN-GSE253903-CD8-ENTRY-STATE-01_PhaseCD_reviewed_exploratory_v1_freeze.json',
'results/tables/HUMAN-GSE253903-FUNCTION-INPUT-REFERENCE-01_selection_evidence_feature_inventory_v1.csv',
'results/tables/HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_primary_all_gene_effects_v1.csv',
'results/tables/HUMAN-GSE253903-C1-REFERENCE-COMPOSITION-SENSITIVITY-01_U_primary_all_gene_effects_v1.csv',
'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_new_reused_independence_v1.csv',
'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_patient_CD8_state_coverage_v1.csv',
'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_author_CD8_substate_coverage_v1.csv',
'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_gene_coverage_v1.csv',
'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_input_availability_v1.csv',
'results/tables/HUMAN-GSE246315-MODULE-VALIDATION-01_full_matrix_inputs_v1.csv',
'results/tables/HUMAN-GSE246315-MODULE-VALIDATION-01_M0_full_count_audit_v1.csv',
'results/tables/HUMAN-GSE246315-MODULE-VALIDATION-01_controller_freeze_v1.json',
'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_Annotations.csv',
'results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/author_samples.csv'
)
$matrixRows = @(Import-Csv 'results/tables/HUMAN-GSE246315-MODULE-VALIDATION-01_full_matrix_inputs_v1.csv')
if ($matrixRows.Count -ne 12) { throw 'Expected 12 existing count matrices.' }
$matrixRecords = foreach ($m in $matrixRows) {
    $f = Get-Item -LiteralPath $m.path
    if ($f.Length -ne [long]$m.bytes -or $m.sha256 -notmatch '^[0-9a-fA-F]{64}$') { throw "Matrix size/hash record conflict: $($m.gsm)" }
    $stem = [IO.Path]::GetFileName($m.path).Replace('_matrix.mtx.gz','')
    foreach ($suffix in @('_features.tsv.gz','_barcodes.tsv.gz')) {
        $inputs += "results/HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1/sources/${stem}${suffix}"
    }
    $inputs += "results/HUMAN_GSE246315_MODULE_VALIDATION_01_v1/run01/patients/$($m.gsm)/author_CD8_cells.csv"
    [pscustomobject]@{gsm=$m.gsm;path=$m.path.Replace('\','/');bytes=$f.Length;sha256=$m.sha256;verification='CURRENT_EXISTENCE_BYTES_ONLY__SHA_FROM_PRIOR_FULL_M0';execution_M0_actual_hash_required=$true}
}
$records = @($inputs | ForEach-Object { Record-File $_ 'FROZEN_SOURCE_OR_PROVENANCE' })
$records | Export-Csv "$tab/${task}_design_inputs_v1.csv" -NoTypeInformation -Encoding utf8
$matrixRecords | Export-Csv "$tab/${task}_matrix_bindings_v1.csv" -NoTypeInformation -Encoding utf8
$spec = [ordered]@{
 task=$task; version='v1'; status='DESIGN_FROZEN_NOT_AUTHORIZED_NOT_STARTED';
 primary_state='IL7R+ Naïve CD8 T cell'; descriptive_state='LEF1+ Naïve CD8 T cell';
 entry='AUTHOR_POST_QC_CD8_EXCLUDING_AUTHOR_MAIT'; expected_entry_n=12818;
 normalize='log1p(10000 * raw_count / full_gene_library)';
 z_baseline='ALL_12_PATIENT_FIXED_NONMAIT_ENTRY_CELL_WEIGHTED'; sd_ddof=1;
 quantile_scope='WITHIN_PATIENT_ALL_FIXED_NONMAIT_ENTRY_NOT_STATE'; quantile_method='linear_type7'; quantiles=@(0.5,0.75);
 memory8=@('TCF7','LEF1','CCR7','SELL','IL7R','LTB','MAL','BCL2');
 memory4=@('TCF7','LEF1','CCR7','IL7R'); terminal2=@('GZMB','FGFBP2');
 effector4=@('GZMK','CCL5','NKG7','GZMH'); cytotoxic4=@('PRF1','GZMB','FGFBP2','GNLY');
 membership_logic='TASKBOOK_SECTION_4_STATIC_PORT_OF_ORIGINAL_CODE';
 primary_candidate='A+B';primary_reference='C+U';sensitivity_reference='U';
 minimum_candidate=5;minimum_reference=10;minimum_patients=6;
 depth_rule='CANDIDATES_WITHIN_REFERENCE_MINMAX_ON_BOTH_LOG1P_UMI_AND_NFEATURE';
 depth_readiness='ALL_ORIGINAL_ELIGIBLE_PATIENTS_RETAIN_5_10';
 allow_state_substitution=$false;allow_threshold_tuning=$false;allow_DE=$false;allow_mapping=$false;
 allow_original_membership_change=$false;allow_Tpex_identity_call=$false;
 workers_max=2;threads_per_worker=1;total_memory_GiB=8;execution_authorized=$false
}
Write-Json $spec "$tab/${task}_design_spec_v1.json"
$coverage = Import-Csv 'results/tables/HUMAN-GSE246315-EXTERNAL-VALIDATION-READINESS-01_author_CD8_substate_coverage_v1.csv'
$capacity = @($coverage | Where-Object { $_.author_state -eq $spec.primary_state } | ForEach-Object {
    [pscustomobject]@{patient_unit=$_.patient_unit;gsm=$_.gsm;author_state=$_.author_state;author_state_total=[int]$_.n;AB_n='NA_NOT_EXECUTED';CU_reference_n='NA_NOT_EXECUTED';U_reference_n='NA_NOT_EXECUTED';paired_status=if([int]$_.n -lt 15){'INSUFFICIENT_TOTAL_CAPACITY_FOR_5_PLUS_10'}else{'NOT_EVALUATED'};basis='EXISTING_AUTHOR_LABEL_COUNTS_ONLY'}
})
if ($capacity.Count -ne 12 -or @($capacity | Where-Object author_state_total -eq 5).Count -ne 1) { throw 'State metadata count conflict.' }
$capacity | Export-Csv "$tab/${task}_design_patient_capacity_v1.csv" -NoTypeInformation -Encoding utf8
# This program performs administrative freeze and metadata-only arithmetic. It never opens an expression matrix.
$checks = @(
 [pscustomobject]@{check='12_existing_matrix_files_bytes_match';pass=($matrixRecords.Count -eq 12)},
 [pscustomobject]@{check='12_preselected_state_metadata_rows';pass=($capacity.Count -eq 12)},
 [pscustomobject]@{check='original_5_10_6_coverage_preserved';pass=($spec.minimum_candidate -eq 5 -and $spec.minimum_reference -eq 10 -and $spec.minimum_patients -eq 6)},
 [pscustomobject]@{check='16_unique_rule_genes';pass=(@(($spec.memory8+$spec.effector4+$spec.cytotoxic4) | Sort-Object -Unique).Count -eq 16)},
 [pscustomobject]@{check='no_existing_source_file_modified';pass=(@($records | Where-Object { (Get-FileHash -LiteralPath $_.path -Algorithm SHA256).Hash.ToLower() -ne $_.sha256 }).Count -eq 0)},
 [pscustomobject]@{check='STATUS_unchanged';pass=((Get-FileHash STATUS.md -Algorithm SHA256).Hash -eq $statusBefore)},
 [pscustomobject]@{check='taskbook_corrects_previous_5_5_summary';pass=((Get-Content $taskbook -Raw).Contains('各≥5'))}
)
if (@($checks | Where-Object { -not $_.pass }).Count) { throw 'Design check failed.' }
$checks | Export-Csv "$tab/${task}_design_checks_v1.csv" -NoTypeInformation -Encoding utf8
$receipt = @{schemaVersion=1;items=@(@{id='frozen-rule-transfer-design';title='规则迁移设计已冻结，尚未执行';queries=@(@{id='design-local-evidence';summary='沿用原5/10/6覆盖规则，预选作者IL7R背景；新候选和参照数量尚未计算。';source=@{label='项目冻结任务书与既有患者状态表';files=@("${task}_executor_task_v1.md",'HUMAN-GSE253903-PATIENT-STATE-FUNCTION-01_executor_task_v1.md',"${task}_design_patient_capacity_v1.csv");caveats=@('作者IL7R背景不是原C1的严格复制。','现有12份计数可复用；本轮未读取表达或进行评分。')}})})}
Write-Json $receipt "$tab/${task}_sources_v1.json"
$log = "start_utc=$start`nend_utc=$((Get-Date).ToUniversalTime().ToString('o'))`ntask=$task`noperation=DESIGN_FREEZE_ONLY`nexpression_read=FALSE`nscientific_scoring=FALSE`nserver_connection=FALSE`ninput_local_hashes=$($records.Count)`nmatrices_size_checked=12`nmatrix_hashes_reused_from_prior_M0=12`nSTATUS_unchanged=TRUE`nvalidation=PASS_WITH_STATE_TRANSFER_LIMITATION`nexecution=NOT_AUTHORIZED_NOT_STARTED`n"
[IO.File]::WriteAllText((Join-Path $root "logs/${task}_design_v1.log"),$log,$utf8)
$outputs = @($taskbook,"scripts/governance/HUMAN_GSE246315_rule_transfer_design_freeze_v1.ps1","$tab/${task}_design_inputs_v1.csv","$tab/${task}_matrix_bindings_v1.csv","$tab/${task}_design_spec_v1.json","$tab/${task}_design_patient_capacity_v1.csv","$tab/${task}_design_checks_v1.csv","$tab/${task}_sources_v1.json","logs/${task}_design_v1.log","$design/PROJECT_CURRENT.md.before","$design/STATUS.md.before")
$frozen = @($outputs | ForEach-Object { Record-File $_ 'DESIGN_ARTIFACT' })
Write-Json ([ordered]@{task=$task;status='DESIGN_FROZEN_EXECUTION_NOT_AUTHORIZED';frozen_utc=(Get-Date).ToUniversalTime().ToString('o');artifacts=$frozen;scientific_inputs=$records;matrix_inputs=$matrixRecords;notes=@('Original results preserved.','Source-only state adaptation; no claim of strict C1 reproduction.','Old readiness 5/5 sentence corrected to original 5/10/6.','PROJECT_CURRENT will be updated after freeze; its before snapshot is administrative context, not immutable future scientific input.')}) $freezePath
$frozen | Format-Table path,sha256 -AutoSize
Get-FileHash -LiteralPath $freezePath,$taskbook -Algorithm SHA256 | Format-List
