$ErrorActionPreference = 'Stop'
$taskDir = 'C:\Users\CYZ20\Documents\单细胞测序\reports\导师汇报_三条路线_20261022_v1\对话整理与汇报手册'
$docPath = Join-Path $taskDir '三份PPT逐页讲解与问答讲稿_20261022.docx'
$pdfPath = Join-Path $taskDir 'render\internal_review.pdf'
$logPath = Join-Path $taskDir 'render\word_render.log'
New-Item -ItemType Directory -Path (Join-Path $taskDir 'render') -Force | Out-Null
$word = $null
$document = $null
try {
    $word = New-Object -ComObject Word.Application
    $word.Visible = $false
    $word.DisplayAlerts = 0
    $document = $word.Documents.Open($docPath, $false, $false)
    $document.Fields.Update() | Out-Null
    $document.Repaginate()
    $document.Fields.Update() | Out-Null
    $document.Save()
    $pageCount = $document.ComputeStatistics(2)
    $document.ExportAsFixedFormat($pdfPath, 17)
    "Canonical renderer unavailable: bundled environment has no soffice.exe. Used Microsoft Word native rendering. Pages=$pageCount; completed=$(Get-Date -Format o)" | Out-File -LiteralPath $logPath -Encoding utf8
    Write-Output "PAGES=$pageCount"
    Write-Output $pdfPath
} finally {
    if ($null -ne $document) { $document.Close(0) }
    if ($null -ne $word) { $word.Quit() }
}
