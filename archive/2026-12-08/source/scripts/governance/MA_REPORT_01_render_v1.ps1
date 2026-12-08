$ErrorActionPreference = 'Stop'
$reportRoot = Join-Path $PSScriptRoot '../../reports/MA-REPORT-01'
$reportRoot = (Resolve-Path -LiteralPath $reportRoot).Path
$inputDoc = Join-Path $reportRoot '小鼠主动脉CD8图谱导师阶段汇报_v1.docx'
$renderDir = Join-Path $reportRoot 'render_final'
New-Item -ItemType Directory -Path $renderDir -Force | Out-Null
$pdfPath = Join-Path $renderDir 'report.pdf'
$wordSession = $null
$openDoc = $null
try {
    $wordSession = New-Object -ComObject Word.Application
    $wordSession.Visible = $false
    $wordSession.DisplayAlerts = 0
    $openDoc = $wordSession.Documents.Open($inputDoc, $false, $true, $false)
    $openDoc.Repaginate()
    $pageCount = $openDoc.ComputeStatistics(2)
    $openDoc.ExportAsFixedFormat($pdfPath, 17)
    Write-Output "WORD_READONLY_EXPORT pages=$pageCount output=$pdfPath"
} finally {
    if ($null -ne $openDoc) { $openDoc.Close(0); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($openDoc) }
    if ($null -ne $wordSession) { $wordSession.Quit(); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($wordSession) }
}
