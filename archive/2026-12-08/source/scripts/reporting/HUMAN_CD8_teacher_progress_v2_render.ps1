$ErrorActionPreference = 'Stop'
$taskRoot = 'C:\Users\CYZ20\Documents\单细胞测序\reports\导师汇报_20261021_v2'
$taskDeck = Join-Path $taskRoot '成品\人源动脉CD8_导师进展汇报_v2.pptx'
$taskPDF = Join-Path $taskRoot '成品\人源动脉CD8_导师进展汇报_v2.pdf'
$taskRender = Join-Path $taskRoot '制作\render'
$priorPowerPoint = @(Get-Process POWERPNT -ErrorAction SilentlyContinue).Count
$taskApp = $null
$taskPresentation = $null
try {
    $taskApp = New-Object -ComObject PowerPoint.Application
    $taskApp.DisplayAlerts = 1
    $taskPresentation = $taskApp.Presentations.Open($taskDeck, -1, 0, 0)
    Write-Output "POWERPOINT_OPEN_OK version=$($taskApp.Version) slides=$($taskPresentation.Slides.Count)"
    $taskPresentation.SaveAs($taskPDF,32)
    for ($i=1; $i -le $taskPresentation.Slides.Count; $i++) {
        $targetPNG = Join-Path $taskRender ('slide_{0:D2}.png' -f $i)
        $taskPresentation.Slides.Item($i).Export($targetPNG, 'PNG',1600,900)
        Write-Output "RENDER_OK slide=$i hidden=$($taskPresentation.Slides.Item($i).SlideShowTransition.Hidden)"
    }
    Write-Output "PDF_EXPORT_OK $taskPDF"
} finally {
    if ($null -ne $taskPresentation) { $taskPresentation.Close(); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskPresentation) }
    if ($null -ne $taskApp) {
        if ($priorPowerPoint -eq 0 -and $taskApp.Presentations.Count -eq 0) { $taskApp.Quit() }
        [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskApp)
    }
}
