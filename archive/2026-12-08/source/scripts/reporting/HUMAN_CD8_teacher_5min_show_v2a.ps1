param([switch]$Render)
$ErrorActionPreference = 'Stop'
$taskRoot = 'C:\Users\CYZ20\Documents\单细胞测序\reports\导师汇报_20261021_v2a'
$priorPowerPoint = @(Get-Process POWERPNT -ErrorAction SilentlyContinue).Count
$taskApp = $null
$taskPresentation = $null
try {
    $taskApp = New-Object -ComObject PowerPoint.Application
    $taskApp.DisplayAlerts = 1
    if (-not $Render) {
        $taskPresentation = $taskApp.Presentations.Open((Join-Path $taskRoot '制作\candidate_notes.pptx'),0,0,0)
        $taskOrder = @(1,4,16,2,8,9,10,11,13,14,15,18)
        [int[]]$taskIds = @($taskOrder | ForEach-Object {$taskPresentation.Slides.Item($_).SlideID})
        $taskShow = $taskPresentation.SlideShowSettings.NamedSlideShows.Add('5分钟汇报',[object]$taskIds)
        $taskPresentation.SlideShowSettings.RangeType = 3
        $taskPresentation.SlideShowSettings.SlideShowName = '5分钟汇报'
        $taskPresentation.SlideShowSettings.AdvanceMode = 1
        $taskPresentation.SaveAs((Join-Path $taskRoot '制作\candidate_show.pptx'),24)
        Write-Output "CUSTOM_SHOW_SAVED name=5分钟汇报 route=$($taskOrder -join ',') slides=$($taskPresentation.Slides.Count)"
    } else {
        $taskPresentation = $taskApp.Presentations.Open((Join-Path $taskRoot '成品\人源动脉CD8_导师汇报_v2a_含五分钟备注.pptx'),-1,0,0)
        Write-Output "POWERPOINT_OPEN_OK version=$($taskApp.Version) slides=$($taskPresentation.Slides.Count) show=$($taskPresentation.SlideShowSettings.SlideShowName) range=$($taskPresentation.SlideShowSettings.RangeType)"
        $taskRender = Join-Path $taskRoot '制作\render'
        New-Item -ItemType Directory -Path $taskRender -Force | Out-Null
        for($i=1;$i -le $taskPresentation.Slides.Count;$i++) {
            $taskPresentation.Slides.Item($i).Export((Join-Path $taskRender ('slide_{0:D2}.png' -f $i)),'PNG',1600,900)
        }
        Write-Output '46_SLIDES_RENDERED'
        Write-Output ('SHOW_SLIDE_IDS=' + ($taskPresentation.SlideShowSettings.NamedSlideShows.Item('5分钟汇报').SlideIDs -join ','))
    }
} finally {
    if ($null -ne $taskPresentation) {$taskPresentation.Close();[void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskPresentation)}
    if ($null -ne $taskApp) {if($priorPowerPoint -eq 0 -and $taskApp.Presentations.Count -eq 0){$taskApp.Quit()};[void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskApp)}
}
