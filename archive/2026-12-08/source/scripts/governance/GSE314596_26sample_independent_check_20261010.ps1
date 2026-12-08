$ErrorActionPreference='Stop'
$prefix='results/tables/GSE314596_26sample_clinical_recheck_20261010'
$objects=Import-Csv results/tables/GSE314596_sample_metadata_summary.csv
$clinical=Get-Content results/HUMAN_CLINICAL_CROSSWALK_02_v1/run01/sources/NIHMS2195233-supplement-Supplemental_Table_1.csv | Select-Object -Skip 1 | ConvertFrom-Csv
$produced=Import-Csv "${prefix}_crosswalk.csv"
$checks=foreach($r in $objects){
 $m=@($clinical | Where-Object { $_.Age.Trim() -ceq $r.Age.Trim() -and $_.Sex.Trim() -ceq $r.Sex.Trim() -and $_.Race.Trim() -ceq $r.Race.Trim() -and $_.'HF etiology'.Trim() -ceq $r.HF.Trim() -and $_.Stent.Trim() -ceq $r.Stent.Trim() })
 $p=@($produced | Where-Object sampleID -CEQ $r.sampleID)
 if($p.Count -ne 1){throw 'Nonunique output row'}
 $ok=([int]$p[0].five_field_n -eq $m.Count) -and ($p[0].five_field_labels -ceq ($m.Label -join '|'))
 [pscustomobject]@{sampleID=$r.sampleID;independent_n=$m.Count;independent_labels=($m.Label -join '|');matches_python=$ok}
}
if(@($checks | Where-Object matches_python -eq $false).Count){throw 'Independent mismatch'}
$pre=Get-Content results/GSE314596_26sample_clinical_recheck_20261010/input_integrity.json -Raw | ConvertFrom-Json
foreach($prop in $pre.PSObject.Properties){if((Get-FileHash -LiteralPath $prop.Value.path).Hash -ne $prop.Value.sha256){throw "Input changed: $($prop.Name)"}}
$checks | Export-Csv "${prefix}_independent_checks.csv" -Encoding UTF8 -NoTypeInformation
$checks | Group-Object independent_n | Select-Object Count,Name | Format-Table -AutoSize
'26/26 independent exact join checks passed; 9/9 input hashes unchanged'
