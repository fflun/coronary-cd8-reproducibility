param([switch]$ResumeAfterTechnicalFailure)
$ErrorActionPreference = 'Stop'
Set-StrictMode -Version Latest
$root = 'C:/Users/CYZ20/Documents/单细胞测序'
$task = 'HUMAN-GSE247238-GSE294291-AUTHOR-CD8-ENTRY-REVIEW-01'
$parent = 'HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_v1'
$tab = Join-Path $root 'results/tables'
$run = Join-Path $root 'results/HUMAN_GSE247238_GSE294291_AUTHOR_CD8_ENTRY_REVIEW_01_v1'
if (Test-Path -LiteralPath $run) {
    if (-not $ResumeAfterTechnicalFailure -or (Test-Path -LiteralPath (Join-Path $run 'metadata_receipt.json'))) { throw 'Output directory exists; completed review must not repeat.' }
    if (Test-Path -LiteralPath (Join-Path $tab ($task+'_v1_cell_evidence_ledger.csv'))) { throw 'Scientific output already exists; inspect before resuming.' }
} else { New-Item -ItemType Directory -Path $run | Out-Null }
$log = Join-Path $run 'execution.jsonl'
function Log-Event($stage, $detail) {
    [ordered]@{time=(Get-Date).ToUniversalTime().ToString('o'); stage=$stage; detail=$detail} | ConvertTo-Json -Compress -Depth 8 | Add-Content -LiteralPath $log -Encoding utf8
}
function B($value) {
    if ([string]$value -ceq 'True') { return $true }
    if ([string]$value -ceq 'False') { return $false }
    throw "Invalid or missing Boolean '$value'"
}
function Get-EntryReviewHash($path) {
    $item = Get-Item -LiteralPath $path
    [pscustomobject]@{path=$path; bytes=$item.Length; sha256=(Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant()}
}
function Save-Csv($suffix, $rows) {
    $dest = Join-Path $tab ($task + '_v1_' + $suffix + '.csv')
    if (Test-Path -LiteralPath $dest) { throw "Would overwrite $dest" }
    $rows | Export-Csv -LiteralPath $dest -NoTypeInformation -Encoding utf8
    return $dest
}
function Gate($early, $plaque, $cut) {
    if ($early -ceq 'NA') { return 'NA' }
    return [string](([int]$early -ge $cut) -and ([int]$plaque -ge $cut))
}
try {
    Log-Event 'START' 'Metadata and existing flags only; no expression, programs or disease comparison.'
    if ($ResumeAfterTechnicalFailure) { Log-Event 'TECHNICAL_REPAIR' 'Renamed H helper: PowerShell built-in h alias resolved to Get-History before the helper. Initial code and error retained; no tally outputs had been written; scientific rules unchanged.' }
    if (-not (B 'True') -or (B 'False')) { throw 'Boolean preflight failed' }
    if ((Gate 'NA' '50' 20) -cne 'NA' -or (Gate '19' '50' 20) -cne 'False' -or (Gate '20' '20' 20) -cne 'True') { throw 'Gate preflight failed' }
    Log-Event 'PREFLIGHT_PASS' @{powershell=$PSVersionTable.PSVersion.ToString(); workers=1; expression_read=$false}
    $overlayPath = Join-Path $tab ($parent + '_cell_evidence_overlay.csv')
    $pairPath = Join-Path $tab ($parent + '_patient_bilateral_coverage.csv')
    $depthPath = Join-Path $tab ($parent + '_within_patient_common_depth_diagnostics.csv')
    $manifestPath = Join-Path $tab ($parent + '_output_manifest.csv')
    $oldPrefix = 'HUMAN-GSE247238-GSE294291-CD8-ENTRY-PAIRED-STATE-01_PhaseA_v1_'
    $protected = @($overlayPath,$pairPath,$depthPath,$manifestPath,
        (Join-Path $tab ($oldPrefix+'core_proposal.csv')),
        (Join-Path $tab ($oldPrefix+'extended_proposal.csv')),
        (Join-Path $tab ($oldPrefix+'boundary_proposal.csv')),
        (Join-Path $root 'PROJECT_CURRENT.md'),(Join-Path $root 'STATUS.md'),
        (Join-Path $root ('reports/tasks/'+$task+'_scope_v1.md')),
        (Join-Path $root 'reports/tasks/HUMAN-GSE247238-GSE294291-CD8-ENTRY-ADAPTATION-01_specification_v1.json'),
        (Join-Path $root 'reports/HUMAN-GSE247238-GSE294291-SOURCE-VERSION-CLOSURE-01_review_v1.md'))
    $pre = @($protected | ForEach-Object { Get-EntryReviewHash $_ })
    $manifest = @(Import-Csv -LiteralPath $manifestPath)
    foreach ($m in $manifest) {
        $p = Join-Path $root $m.path
        $h = Get-EntryReviewHash $p
        if ($h.sha256 -cne $m.sha256 -or $h.bytes -ne [long]$m.bytes) { throw "Parent manifest mismatch: $($m.path)" }
    }
    foreach($spec in @(@('core_proposal',473),@('extended_proposal',658),@('boundary_proposal',3746))) {
        $n = @(Import-Csv -LiteralPath (Join-Path $tab ($oldPrefix+$spec[0]+'.csv'))).Count
        if($n -ne $spec[1]) { throw "Old list row count mismatch $($spec[0])" }
    }
    Log-Event 'INPUTS_PASS' @{parent_outputs=$manifest.Count; protected_inputs=$pre.Count; old_lists='473/658/3746'}
    $all = @(Import-Csv -LiteralPath $overlayPath)
    if ($all.Count -ne 4404 -or @($all.cell_key | Select-Object -Unique).Count -ne 4404) { throw 'Cell-key closure failed' }
    $author = @($all | Where-Object { B $_.author_CD8 })
    if ($author.Count -ne 1894) { throw 'Author CD8 denominator mismatch' }
    $ledger = @(foreach ($c in $author) {
        if (-not (B $c.author_T) -or $c.final_low_level_celltype -notin @('CD8_TEM','CD8_TEFF')) { throw 'Author annotation mismatch' }
        $valid = B $c.cb_evaluable
        $conflict = if($valid){ B $c.cb_any_shadow_conflict }else{$null}
        $include = $valid -and -not $conflict
        if ($include -ne (B $c.cb_author_context_only_envelope)) { throw 'Existing envelope mismatch' }
        $stratum = if(-not $valid){'NOT_EVALUABLE'} elseif($conflict){'OBSERVED_MULTIGENE_CONFLICT_HOLD'} elseif(B $c.cb_P1_DIRECT){'DIRECT_P1'} elseif(B $c.cb_P2_PARTIAL_MULTI){'PARTIAL_P2'} else{'AUTHOR_CONTEXT_UNDERDETECTED_P3'}
        [pscustomobject]@{
            cell_key=$c.cell_key; patient=$c.patient; condition=$c.condition; original_sample=$c.original_sample;
            author_label=$c.final_low_level_celltype; broad_entry_accepted=$include; evidence_stratum=$stratum;
            old_conflict=$c.cb_old_any_conflict; shadow_conflict=$c.cb_any_shadow_conflict;
            conflict_reasons=$c.cb_conflict_reasons; raw_conflict=$c.raw_any_shadow_conflict;
            raw_author_context_envelope=$c.raw_author_context_only_envelope;
            doublet_class=$c.'scDblFinder.class'; doublet_score_warning=$c.doublet_score_gt_0_5;
            old_core=$c.core_proposal; old_extended=$c.extended_proposal;
            old_R1=$c.cb_R1; old_R2=$c.cb_R2; existing_count_total=$c.cellbender_counts;
            individual_identity_confirmed=$false; program_evaluated=$false
        }
    })
    $pairs = @(Import-Csv -LiteralPath $pairPath)
    $depth = @(Import-Csv -LiteralPath $depthPath | Where-Object layer -eq 'cb')
    $coverage = @(foreach($p in ($pairs | Sort-Object { [int]($_.patient -replace 'CAR','') })) {
        $out = [ordered]@{patient=$p.patient; paired_tissues=$p.paired_tissues}
        foreach($tissue in @('Control','Plaque')) {
            $prefix = if($tissue -eq 'Control'){'early'}else{'plaque'}
            $c = @($ledger | Where-Object { $_.patient -eq $p.patient -and $_.condition -eq $tissue })
            $absent = $tissue -eq 'Control' -and -not (B $p.paired_tissues)
            $kept = @($c | Where-Object broad_entry_accepted)
            $out[$prefix+'_author_n'] = if($absent){'NA'}else{$c.Count}
            $out[$prefix+'_entry_n'] = if($absent){'NA'}else{$kept.Count}
            foreach($s in @('DIRECT_P1','PARTIAL_P2','AUTHOR_CONTEXT_UNDERDETECTED_P3','OBSERVED_MULTIGENE_CONFLICT_HOLD','NOT_EVALUABLE')) {
                $out[$prefix+'_'+$s] = if($absent){'NA'}else{@($c | Where-Object evidence_stratum -eq $s).Count}
            }
            $out[$prefix+'_score_warning_n'] = if($absent){'NA'}else{@($kept | Where-Object { B $_.doublet_score_warning }).Count}
            $d = @($depth | Where-Object { $_.patient -eq $p.patient -and $_.condition -eq $tissue })
            if($d.Count -ne 1){throw 'Depth-record uniqueness failed'}
            $out[$prefix+'_existing_common_depth_status'] = $d[0].status
            $out[$prefix+'_common_depth_entry_n'] = if($d[0].status -eq 'EVALUABLE_DIAGNOSTIC_ONLY') {
                @($kept | Where-Object { [double]$_.existing_count_total -ge [double]$d[0].common_low -and [double]$_.existing_count_total -le [double]$d[0].common_high }).Count
            } else {'NA'}
        }
        $out['both_ge20'] = Gate ([string]$out.early_entry_n) ([string]$out.plaque_entry_n) 20
        $out['both_ge50'] = Gate ([string]$out.early_entry_n) ([string]$out.plaque_entry_n) 50
        $out['same_recorded_batch']=$p.same_recorded_batch
        $out['barcode_supported_both_sides']=$p.barcode_supported_both_sides
        $out['exact_cell_level_GSM_link_certified']=$false
        $out['Phase_B_C']='NOT_STARTED_NOT_AUTHORIZED'
        [pscustomobject]$out
    })
    $flagFields=@('gamma_delta_flag','NK_flag','competing_CD4_flag','myeloid_boundary_flag','B_boundary_flag','mural_boundary_flag','endothelial_boundary_flag','NK_partial_conflict_alert')
    $flags = @(foreach($f in $flagFields){
        [pscustomobject]@{flag=$f; author_CD8_flagged_n=@($author | Where-Object { B $_.('cb_'+$f) }).Count; denominator=1894; mutually_exclusive=$false; confirmed_other_lineage=$false}
    })
    $main = @($coverage | Where-Object both_ge20 -ceq 'True')
    $high = @($coverage | Where-Object both_ge50 -ceq 'True')
    $summary=[ordered]@{
        task=$task; status='METADATA_ADJUDICATION_EVIDENCE_COMPLETE'; source_author_CD8=$author.Count;
        broad_entry=@($ledger | Where-Object broad_entry_accepted).Count;
        strata=@($ledger | Group-Object evidence_stratum | ForEach-Object { @{stratum=$_.Name; n=$_.Count} });
        eligible_ge20=@($main.patient); eligible_ge50=@($high.patient);
        eligible_ge20_samebatch=@(($main | Where-Object same_recorded_batch -ceq 'True').patient);
        eligible_ge20_samplebridge=@(($main | Where-Object barcode_supported_both_sides -ceq 'True').patient);
        eligible_ge20_samebatch_and_samplebridge=@(($main | Where-Object { $_.same_recorded_batch -ceq 'True' -and $_.barcode_supported_both_sides -ceq 'True' }).patient);
        parent_manifest_pass=$manifest.Count; expression_read=$false; new_marker_thresholds=$false; program_scoring=$false; disease_comparison=$false;
        old_scientific_lists_replaced=$false; patient_mapping_upgraded=$false
    }
    if($ledger.Count -ne 1894 -or @($coverage).Count -ne 17){throw 'Output closure mismatch'}
    $outputs=@()
    $outputs+=Save-Csv 'cell_evidence_ledger' $ledger
    $outputs+=Save-Csv 'patient_paired_coverage' $coverage
    $outputs+=Save-Csv 'conflict_flags' $flags
    $summaryPath=Join-Path $run 'metadata_receipt.json'
    $summary | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath $summaryPath -Encoding utf8
    $outputs+=$summaryPath
    $post=@(foreach($p in $pre){ $h=Get-EntryReviewHash $p.path; [pscustomobject]@{path=$p.path; bytes_pre=$p.bytes; bytes_post=$h.bytes; sha256_pre=$p.sha256; sha256_post=$h.sha256; unchanged=($p.sha256 -ceq $h.sha256 -and $p.bytes -eq $h.bytes)} })
    if(@($post | Where-Object { -not $_.unchanged }).Count){throw 'Protected input changed'}
    $outputs+=Save-Csv 'input_integrity' $post
    Log-Event 'COMPLETE' $summary
    $outputs+=$log
    $outputs+=$PSCommandPath
    $manifestOut=Save-Csv 'output_manifest' @($outputs | ForEach-Object { Get-EntryReviewHash $_ })
    $summary | ConvertTo-Json -Depth 8
    Write-Output "Output manifest: $manifestOut"
} catch {
    Log-Event 'ERROR' $_.Exception.Message
    throw
}
