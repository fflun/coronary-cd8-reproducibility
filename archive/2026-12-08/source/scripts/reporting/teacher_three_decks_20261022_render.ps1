$ErrorActionPreference = 'Stop'
$taskRoot = 'C:\Users\CYZ20\Documents\单细胞测序\reports\导师汇报_三条路线_20261022_v1'
$priorPowerPoint = @(Get-Process POWERPNT -ErrorAction SilentlyContinue).Count
$taskApp = $null
$taskPresentation = $null
try {
    $taskApp = New-Object -ComObject PowerPoint.Application
    $taskApp.DisplayAlerts = 1
    $taskFiles = Get-ChildItem -LiteralPath (Join-Path $taskRoot '成品') -Filter '*_正式版.pptx' | Sort-Object Name
    foreach ($taskFile in $taskFiles) {
        $taskRender = Join-Path $taskRoot ('制作\' + $taskFile.Name.Substring(0,2) + '\final\render')
        [void](New-Item -ItemType Directory -Path $taskRender -Force)
        $taskPresentation = $taskApp.Presentations.Open($taskFile.FullName,-1,0,0)
        Write-Output "POWERPOINT_OPEN_OK deck=$($taskFile.Name) version=$($taskApp.Version) slides=$($taskPresentation.Slides.Count)"
        $taskPresentation.SaveAs([IO.Path]::ChangeExtension($taskFile.FullName,'.pdf'),32)
        for ($i=1; $i -le $taskPresentation.Slides.Count; $i++) {
            $targetPNG = Join-Path $taskRender ('slide_{0:D2}.png' -f $i)
            $taskPresentation.Slides.Item($i).Export($targetPNG,'PNG',1600,900)
            Write-Output "RENDER_OK deck=$($taskFile.Name.Substring(0,2)) slide=$i hidden=$($taskPresentation.Slides.Item($i).SlideShowTransition.Hidden)"
        }
        $taskPresentation.Close()
        [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskPresentation)
        $taskPresentation = $null
    }
} finally {
    if ($null -ne $taskPresentation) { $taskPresentation.Close(); [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskPresentation) }
    if ($null -ne $taskApp) {
        if ($priorPowerPoint -eq 0 -and $taskApp.Presentations.Count -eq 0) { $taskApp.Quit() }
        [void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskApp)
    }
}
