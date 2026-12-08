$ErrorActionPreference='Stop'
$root='C:/Users/CYZ20/Documents/单细胞测序/results/GSE314596_sample20_source_recheck_20261010'
$source=Get-Content "$root/initial_global_annotate.Rmd" -Raw
$blocks=[regex]::Matches($source,'(?s)fun <- function\(x\) \{(?<body>.*?)\}\s*cor\$(?<field>Age|Sex|Race|HF|Disease|Stent) <- mapply\(fun, cor\$sampleID\)')
$clinical=Get-Content 'results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv' | Select-Object -Skip 1 | ConvertFrom-Csv
$local=Import-Csv 'results/tables/GSE314596_sample_metadata_summary.csv'
$rows=foreach($sid in @('sample20','sample48')) {
 $values=@{}
 foreach($b in $blocks) {
  $m=[regex]::Match($b.Groups['body'].Value,('x == "'+$sid+'"\)\s*\{\s*"?(?<value>[^"\}\s]+)"?\s*\}'))
  if($m.Success){$values[$b.Groups['field'].Value]=$m.Groups['value'].Value}
 }
 if($values.Count -ne 6){throw "Incomplete author field extraction for $sid"}
 $old=@($local | Where-Object sampleID -eq $sid)
 if($old.Count -ne 1){throw 'Local sample not unique'}
 foreach($k in $values.Keys){if([string]$old[0].$k -cne [string]$values[$k]){throw "Object-author discrepancy $sid $k"}}
 $m4=@($clinical | Where-Object { $_.Age -ceq $values.Age -and $_.Sex -ceq $values.Sex -and $_.Race -ceq $values.Race -and $_.'HF etiology' -ceq $values.HF })
 $m5=@($m4 | Where-Object Stent -CEQ $values.Stent)
 [pscustomobject]@{sampleID=$sid;Age=$values.Age;Sex=$values.Sex;Race=$values.Race;HF=$values.HF;Stent=$values.Stent;author_Disease_code=$values.Disease;four_field_labels=($m4.Label -join '|');five_field_labels=($m5.Label -join '|');five_field_match_count=$m5.Count;author_matches_local=$true;direct_ID_crosswalk_found=$false;status='UNIQUE_COMPOSITE_MATCH_NOT_DIRECT_ID_CERTIFICATION'}
}
$rows | Export-Csv "$root/sample20_sample48_evidence_match.csv" -NoTypeInformation -Encoding UTF8
$rows | Format-Table -AutoSize
$checks=@(
 @{file='initial_mergeFiles.Rmd';md5='97e859b6624a1828ed15409759feb7a6'},
 @{file='initial_global_annotate.Rmd';md5='f89978f0bdf475aa7c8176fbff95c09c'}
)
foreach($c in $checks){if((Get-FileHash "$root/$($c.file)" -Algorithm MD5).Hash -ne $c.md5){throw 'Zenodo MD5 mismatch'}}
[ordered]@{time=(Get-Date).ToUniversalTime().ToString('o');clinical_rows=$clinical.Count;clinical_fields=@($clinical[0].PSObject.Properties).Count;author_to_local_fields_checked=12;all_12_equal=$true;zenodo_published_md5_matches=2;new_expression_analysis=$false;frozen_metadata_changed=$false} | ConvertTo-Json | Set-Content "$root/match_check_receipt.json" -Encoding UTF8
