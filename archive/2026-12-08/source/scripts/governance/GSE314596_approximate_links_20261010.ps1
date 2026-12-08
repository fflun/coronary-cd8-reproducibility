$ErrorActionPreference='Stop'
$root='C:/Users/CYZ20/Documents/单细胞测序'
$inputPath="$root/results/tables/GSE314596_26sample_clinical_recheck_20261010_crosswalk.csv"
$outPath="$root/results/tables/GSE314596_26sample_approximate_link_overlay_20261010.csv"
if(Test-Path -LiteralPath $outPath){throw 'No overwrite'}
$pre=(Get-FileHash -LiteralPath $inputPath).Hash
$rows=Import-Csv -LiteralPath $inputPath
if($rows.Count -ne 26){throw 'Unexpected sample count'}
$output=foreach($r in $rows){
 $suggested=$r.provisional_clinical_Label
 $alternatives='';$assumption='None beyond unique composite linkage; not a direct ID dictionary'
 $grade='UNIQUE_COMPOSITE_PROVISIONAL';$conflict=''
 switch($r.sampleID){
  'sample19' {$suggested='T1068';$alternatives='D1119';$grade='APPROXIMATE_ASSUMPTION_DEPENDENT';$assumption='Prefer agreement of Age/Sex/Race/HF over Stent; equal unweighted mismatch count with D1119, so this is not uniquely nearest';$conflict='Stent author=0; proposed clinical row=1'}
  'sample26' {$suggested='D23-01-21';$grade='APPROXIMATE_SEMANTIC_HYPOTHESIS';$assumption='Treat author HF=Donor as procurement context, not HF etiology; this interpretation is unconfirmed';$conflict='Author HF=Donor; clinical HF etiology=ICM; clinical Txp/LVAD=Donor'}
  'sample37' {$suggested='NA';$alternatives='T1117|T1131';$grade='AMBIGUOUS_WITH_CONFLICT';$assumption='No arbitrary tie-breaking or assignment by row order; do not assume different patients from sample47';$conflict='Stent author=0; both possible clinical rows=1'}
  'sample47' {$suggested='NA';$alternatives='T1117|T1131';$grade='AMBIGUOUS_EXACT_TIE';$assumption='No arbitrary tie-breaking or assignment by elimination using sample37';$conflict='Two exact composite matches'}
 }
 [pscustomobject]@{sampleID=$r.sampleID;original_link_class=$r.link_class;original_provisional_Label=$r.provisional_clinical_Label;suggested_Label=$suggested;alternative_Labels=$alternatives;overlay_grade=$grade;assumption=$assumption;conflict=$conflict;author_HF_unchanged=$r.author_HF;author_Stent_unchanged=$r.author_Stent;author_Disease_unchanged=$r.author_Disease;n_CD8=$r.n_CD8;n_candidate127=$r.n_candidate127;patient_identity_confirmed=$false;independent_patient_confirmed=$false;author_error_proven=$false;formal_patient_inference_authorized=$false}
}
$output | Export-Csv -LiteralPath $outPath -NoTypeInformation -Encoding UTF8
if((Get-FileHash -LiteralPath $inputPath).Hash -ne $pre){throw 'Original changed'}
if(@($output | Where-Object suggested_Label -ne 'NA').Count -ne 24){throw 'Unexpected suggested link count'}
if(($output | Measure-Object n_CD8 -Sum).Sum -ne 13330 -or ($output | Measure-Object n_candidate127 -Sum).Sum -ne 121){throw 'Coverage mismatch'}
[ordered]@{date='2026-10-10';input_path=$inputPath;input_pre_post_same=$true;input_sha256=$pre;output_path=$outPath;output_sha256=(Get-FileHash -LiteralPath $outPath).Hash;rows=26;unique_composite=22;approximate_assumption_dependent=2;unresolved=2;expression_analysis=$false;frozen_edits=$false} | ConvertTo-Json | Set-Content -LiteralPath "$root/results/tables/GSE314596_26sample_approximate_link_overlay_20261010_receipt.json" -Encoding UTF8
'Overlay saved: 22 unique-composite provisional + 2 assumption-dependent suggestions + 2 unresolved. Original unchanged.'
