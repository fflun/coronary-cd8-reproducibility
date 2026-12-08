$ErrorActionPreference='Stop'
$root='C:/Users/CYZ20/Documents/单细胞测序'
$run=Join-Path $root 'results/GSE314596_26sample_clinical_recheck_20261010'
$pre=Get-Content "$run/input_integrity.json" -Raw | ConvertFrom-Json
foreach($prop in $pre.PSObject.Properties){if((Get-FileHash -LiteralPath $prop.Value.path).Hash -ne $prop.Value.sha256){throw "Protected input changed: $($prop.Name)"}}
$paths=@(Get-ChildItem "$root/results/tables/GSE314596_26sample_clinical_recheck_20261010_*.csv" -File)
$paths+=Get-Item "$root/reports/GSE314596_26sample_clinical_recheck_20261010.md"
$paths+=Get-Item "$root/scripts/governance/GSE314596_26sample_clinical_recheck_20261010.py"
$paths+=Get-Item "$root/scripts/governance/GSE314596_26sample_independent_check_20261010.ps1"
$paths+=Get-Item "$root/scripts/governance/GSE314596_26sample_seal_audit_20261010.ps1"
$paths+=Get-ChildItem -LiteralPath $run -File | Where-Object Name -ne 'output_manifest.csv'
$rows=foreach($p in $paths){[pscustomobject]@{path=$p.FullName;bytes=$p.Length;sha256=(Get-FileHash -LiteralPath $p.FullName).Hash;rows=if($p.Extension -eq '.csv'){@(Import-Csv -LiteralPath $p.FullName).Count}else{'NA'}}}
$rows | Export-Csv "$run/output_manifest.csv" -NoTypeInformation -Encoding UTF8
foreach($r in Import-Csv "$run/output_manifest.csv"){if((Get-FileHash -LiteralPath $r.path).Hash -ne $r.sha256 -or (Get-Item -LiteralPath $r.path).Length -ne [long]$r.bytes){throw 'Manifest readback mismatch'}}
"Manifest readback PASS: $($rows.Count) files; protected inputs 9/9 unchanged"
