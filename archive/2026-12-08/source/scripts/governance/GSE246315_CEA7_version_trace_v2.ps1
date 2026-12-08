$ErrorActionPreference = 'Stop'
$project = 'C:\Users\CYZ20\Documents\单细胞测序'
$prior = 'C:\Users\CYZ20\Documents\Codex\2026-10-11\task\gse246315_source_followup_20261013_v1'
$q2 = 'C:\Users\CYZ20\Documents\Codex\2026-10-11\task\gse246315_q2_six_patient_exploration_20261013_v1'
$out = Join-Path $project 'results\HUMAN_GSE246315_AUTHOR_QC_LINEAGE_CHECK_01_v2'
if (Test-Path -LiteralPath $out) { throw 'Output already exists; preserve it.' }
$bindingPath = Join-Path $prior 'results\tables\public_code_and_annotation_binding.csv'
$cellPath = Join-Path $prior 'results\tables\CEA7_16_direct_matrix_verification.csv'
$annotationPath = Join-Path $project 'results\HUMAN_GSE246315_EXTERNAL_VALIDATION_READINESS_01_v1\sources\author_Annotations.csv'
$effectPath = Join-Path $q2 'results\tables\GZMA_CST7_summary.csv'
$binding = @(Import-Csv -LiteralPath $bindingPath)
$inputs = @($binding.local_path) + @($bindingPath,$cellPath,$effectPath,(Join-Path $q2 'results\tables\flagged_cells_by_model.csv'),(Join-Path $project 'PROJECT_CURRENT.md'),(Join-Path $project 'STATUS.md'))
$inputs += @('github_QC_commits.json','github_annotation_commits.json','github_samples_commits.json','GSM8393431_full.txt','github_repo_head.json') | ForEach-Object { Join-Path $prior ('sources\'+$_) }
$pre = @{}
foreach ($p in ($inputs | Select-Object -Unique)) { $pre[$p] = (Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash }
foreach ($b in $binding) { if ($pre[$b.local_path] -ne $b.sha256) { throw "Binding mismatch: $($b.repo_path)" } }
$annotation = @(Import-Csv -LiteralPath $annotationPath)
$lookup = @{}
foreach ($a in $annotation) {
  $key = $a.sample+'::'+$a.barcode
  if ($lookup.ContainsKey($key)) { throw 'Duplicate annotation composite key' }
  $lookup[$key] = $a
}
$cells = @(Import-Csv -LiteralPath $cellPath)
if ($cells.Count -ne 16) { throw 'Wrong target count' }
$trace = foreach ($c in $cells) {
  if (-not $lookup.ContainsKey($c.cell_key)) { throw 'Missing annotation' }
  $a = $lookup[$c.cell_key]
  if ($a.annotation_fine -ne $c.public_annotation_fine) { throw 'Annotation disagreement' }
  if ($c.original_vector_equals_npz -ne 'True') { throw 'Prior vector evidence not PASS' }
  [PSCustomObject]@{
    cell_key=$c.cell_key; original_group=$c.group; author_annotation=$a.annotation_fine
    exact_annotation_match=$true; nFeature_from_prior_matrix_verification=$c.original_matrix_nFeature
    nCount_from_prior_matrix_verification=$c.original_UMI; mt_percent=$c.percent_mt
    prior_full_vector_equality=$true; public_CEA7_nFeature_gt700=$c.static_nFeature_gt700
    public_CEA7_nCount_lt10000=$c.UMI_lt10000; public_CEA7_mt_lt10=$c.mt_lt10
    Q2_existing_membership=$c.Q2_keep; Q3_existing_membership=$c.Q3_keep
    actual_final_author_QC_status='UNKNOWN'; author_exception_or_count_version_explanation='NOT_FOUND_IN_CHECKED_PUBLIC_RECORDS'
    expression_reread_this_task=$false
  }
}
$effects = @(Import-Csv -LiteralPath $effectPath | Where-Object {$_.model -in @('Q2_6','Q2_6_dropflag','Q3_5','Q3_5_dropflag')} | Select-Object model,source_symbol,logFC,FDR_fixed853)
if ($effects.Count -ne 8) { throw 'Wrong existing sensitivity row count' }
$post = foreach ($p in $pre.Keys) {
  $hash = (Get-FileHash -LiteralPath $p -Algorithm SHA256).Hash
  if ($hash -ne $pre[$p]) { throw "Input changed: $p" }
  [PSCustomObject]@{path=$p;sha256=$hash;pre_post_same=$true}
}
New-Item -ItemType Directory -Path $out | Out-Null
$trace | Export-Csv -LiteralPath (Join-Path $out 'CEA7_16_version_trace.csv') -NoTypeInformation -Encoding utf8
$effects | Export-Csv -LiteralPath (Join-Path $out 'existing_sensitivity_excerpt_NO_REFIT.csv') -NoTypeInformation -Encoding utf8
$receipt = [ordered]@{
  checked_at=(Get-Date).ToString('o'); scope='Existing code, annotations, receipts and result tables only'
  annotation_rows=$annotation.Count; exact_target_matches=$trace.Count; public_binding_hashes_checked=$binding.Count
  public_commit='589687ff3dd12cfc41e1039416be2522e17bd1e7'; candidate_count=@($cells|Where-Object group -eq 'candidate').Count
  reference_count=@($cells|Where-Object group -eq 'reference').Count
  Q2_target_count=@($cells|Where-Object Q2_keep -eq 'True').Count; Q3_target_count=@($cells|Where-Object Q3_keep -eq 'True').Count
  original_expression_reads=0; model_runs=0; candidate_changes=0; input_checks=@($post)
  conclusion='Public file identity confirmed; actual author final-QC stage remains unresolved. No evidence from existing targeted sensitivity that the flagged cells determine CST7/GZMA effects.'
}
$receipt | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath (Join-Path $out 'check_receipt.json') -Encoding utf8
$cards = @{
  schemaVersion=1; items=@(
    @{id='code-count-annotation-version';title='作者做过QC，但16细胞的最终保留依据尚未查明';queries=@(@{
      id='fixed-public-version';summary='19份公开版本绑定文件hash一致。16个CEA7条码全部精确匹配作者注释；计数一致性复用既有全向量核验。';source=@{
        label='固定作者代码、注释与CEA7核验记录';caveats=@('公开QC与注释的文件历史均指向2024年7月16日首次提交；同次公开不证明来自同一实际运行对象。','16个细胞检出基因405–697，与公开CEA7阈值大于700不一致；未找到可确认的例外或版本解释。','本轮未重新读取表达矩阵或运行模型。')
      }
    })},
    @{id='existing-sensitivity-impact';title='既有敏感性不支持少数疑点细胞决定两个关注基因的结果';queries=@(@{
      id='existing-q2-q3';source=@{label='已完成的六患者Q2及五患者Q3敏感性结果';caveats=@('Q2只包含16个疑点中的8个，Q3包含3个；不是本轮新算，也不是原八患者模型全16个删除实验。','Q2的CST7有统计支持，GZMA主分析FDR仍未显著；剔除疑点不改变此判断。','该检查不能消除全队列QC、深度及状态混杂限制。')};rows=$effects;columns=@('model','source_symbol','logFC','FDR_fixed853')
    })}
  )
}
$cards|ConvertTo-Json -Depth 10|Set-Content -LiteralPath (Join-Path $out 'sources_receipt.json') -Encoding utf8
[PSCustomObject]@{output=$out;target_rows=$trace.Count;hash_checked=$binding.Count;protected_inputs=$pre.Count;expression_reads=0;model_runs=0}|ConvertTo-Json
