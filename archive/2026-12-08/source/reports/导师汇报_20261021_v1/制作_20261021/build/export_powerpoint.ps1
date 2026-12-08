$ErrorActionPreference = 'Stop'
$root = 'C:\Users\CYZ20\Documents\单细胞测序\reports\导师汇报_20261021_v1'
$deckPath = Join-Path $root '成品_20261021\单细胞科研全流程汇报_20261021_放映版.pptx'
$pdfPath = Join-Path $root '成品_20261021\单细胞科研全流程汇报_20261021_放映版.pdf'
$renderDir = Join-Path $root '制作_20261021\powerpoint_render_final'
New-Item -ItemType Directory -Force -Path $renderDir | Out-Null
$pptApp = $null
$deck = $null
try {
    $pptApp = New-Object -ComObject PowerPoint.Application
    $pptApp.DisplayAlerts = 1
    $deck = $pptApp.Presentations.Open($deckPath, -1, 0, 0)
    Write-Output "POWERPOINT_OPEN_OK slides=$($deck.Slides.Count) version=$($pptApp.Version)"
    $deck.SaveAs($pdfPath, 32)
    for ($i = 1; $i -le $deck.Slides.Count; $i++) {
        $p = Join-Path $renderDir ('slide_{0:D2}.png' -f $i)
        $deck.Slides.Item($i).Export($p, 'PNG', 1600, 900)
        Write-Output "POWERPOINT_RENDER_OK $i"
    }
    Write-Output "PDF_EXPORT_OK $pdfPath"
} finally {
    if ($null -ne $deck) { $deck.Close(); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($deck) }
    if ($null -ne $pptApp) { $pptApp.Quit(); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($pptApp) }
}
