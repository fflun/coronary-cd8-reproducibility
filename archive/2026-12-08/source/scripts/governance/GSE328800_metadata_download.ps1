$ErrorActionPreference = 'Stop'
$root = 'C:/Users/CYZ20/Documents/单细胞测序/results/HUMAN_GSE328800_METADATA_EXTRACT_01'
New-Item -ItemType Directory -Force -Path "$root/input", "$root/logs", "$root/tables" | Out-Null
$url = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE328nnn/GSE328800/suppl/GSE328800_coronary_RNA_annotated.rds'
$dest = "$root/input/GSE328800_coronary_RNA_annotated.rds"
$log = "$root/logs/download.log"
function Record($s) { "$(Get-Date -Format o) $s" | Out-File -LiteralPath $log -Append -Encoding utf8 }
Record "START metadata-only authorization; source=$url; no expression analysis"
if (Test-Path -LiteralPath $dest) { Record 'EXISTING COMPLETE-NAME FILE: no redownload'; exit 0 }
for ($attempt=1; $attempt -le 2; $attempt++) {
  Record "ATTEMPT $attempt curl HTTPS GET; connect-timeout=30; max-time=3600; low-speed=1024/120"
  & curl.exe --fail --location --connect-timeout 30 --max-time 3600 --speed-limit 1024 --speed-time 120 --dump-header "$root/logs/headers_$attempt.txt" --output "$dest.partial" $url 2> "$root/logs/curl_$attempt.stderr"
  $code=$LASTEXITCODE
  Record "END ATTEMPT $attempt exit=$code partial_bytes=$((Get-Item -LiteralPath "$dest.partial" -ErrorAction SilentlyContinue).Length)"
  if ($code -eq 0) {
    Move-Item -LiteralPath "$dest.partial" -Destination $dest
    Get-FileHash -LiteralPath $dest -Algorithm SHA256 | Select-Object Path,Hash | ConvertTo-Json | Out-File -LiteralPath "$root/logs/download_sha256.json" -Encoding utf8
    Record "DOWNLOAD COMPLETE bytes=$((Get-Item -LiteralPath $dest).Length)"
    exit 0
  }
  if ($code -eq 22 -or $code -eq 60) { Record 'ACCESS/TLS ERROR: stop for inspection, no blind retry'; exit $code }
  if ($attempt -eq 1) {
    if (Test-Path -LiteralPath "$dest.partial") { Move-Item -LiteralPath "$dest.partial" -Destination "$dest.attempt1.partial" }
    Record 'TEMPORARY FAILURE: wait 60 seconds then sole retry'
    Start-Sleep -Seconds 60
  }
}
Record 'RETRY BUDGET EXHAUSTED: STOP; user intervention required'
exit 1
