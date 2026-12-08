param([string]$Url,[string]$Name)
$ErrorActionPreference='Stop'
$root='C:/Users/CYZ20/Documents/单细胞测序/results/GSE314596_sample20_source_recheck_20261010'
if ($Name -notmatch '^[a-zA-Z0-9_.-]+$') {throw 'Invalid filename'}
if (Test-Path "$root/$Name") {throw 'Source already saved; no overwrite'}
$receipt=[ordered]@{start=(Get-Date).ToUniversalTime().ToString('o');url=$Url;method='GET';attempt=1}
try {
 Invoke-WebRequest -Uri $Url -UseBasicParsing -TimeoutSec 40 -Headers @{'User-Agent'='ReadOnlyMetadataAudit'} -OutFile "$root/$Name"
 $receipt.status='SUCCESS'; $receipt.bytes=(Get-Item "$root/$Name").Length
 $receipt.sha256=(Get-FileHash "$root/$Name" -Algorithm SHA256).Hash
} catch { $receipt.error=$_.Exception.Message; $receipt.status='STOP_AND_INSPECT'; throw }
finally { $receipt.end=(Get-Date).ToUniversalTime().ToString('o'); $receipt | ConvertTo-Json | Set-Content "$root/$Name.receipt.json" -Encoding UTF8 }
