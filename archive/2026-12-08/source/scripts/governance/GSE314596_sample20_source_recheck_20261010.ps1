$ErrorActionPreference = 'Stop'
$auditRoot = 'C:/Users/CYZ20/Documents/单细胞测序/results/GSE314596_sample20_source_recheck_20261010'
New-Item -ItemType Directory -Path $auditRoot -Force | Out-Null
$sourceUrl = 'https://api.github.com/repos/jamrute/fap-bite-atherosclerosis/git/trees/main?recursive=1'
$entry = [ordered]@{start=(Get-Date).ToUniversalTime().ToString('o');url=$sourceUrl;method='GET';attempt=1}
try {
  $response = Invoke-WebRequest -Uri $sourceUrl -UseBasicParsing -TimeoutSec 40 -Headers @{'User-Agent'='ReadOnlyMetadataAudit'}
  $response.Content | Set-Content -LiteralPath "$auditRoot/github_tree.json" -Encoding UTF8
  $entry.status=[int]$response.StatusCode
  $tree=$response.Content | ConvertFrom-Json
  $tree.tree | Select-Object path,size,sha | ConvertTo-Json -Depth 4
} catch {
  $entry.error=$_.Exception.Message
  $entry.stop='No automatic retry; inspect error before any further request'
} finally {
  $entry.end=(Get-Date).ToUniversalTime().ToString('o')
  $entry | ConvertTo-Json | Set-Content -LiteralPath "$auditRoot/github_request_receipt.json" -Encoding UTF8
}
