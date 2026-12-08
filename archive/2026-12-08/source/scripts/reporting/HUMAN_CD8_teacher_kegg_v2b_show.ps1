param([switch]$Render)
$ErrorActionPreference='Stop'
$taskRoot='C:\Users\CYZ20\Documents\单细胞测序\reports\导师汇报_20261022_v2b'
$priorPowerPoint=@(Get-Process POWERPNT -ErrorAction SilentlyContinue).Count
$taskApp=$null
$taskPresentation=$null
try {
 $taskApp=New-Object -ComObject PowerPoint.Application
 $taskApp.DisplayAlerts=1
 if(-not $Render){
  $taskPresentation=$taskApp.Presentations.Open((Join-Path $taskRoot '制作\candidate_notes.pptx'),0,0,0)
  $taskOrder=@(1,4,16,2,8,9,10,11,13,14,15,18)
  [int[]]$taskIds=@($taskOrder | ForEach-Object {$taskPresentation.Slides.Item($_).SlideID})
  for($j=$taskPresentation.SlideShowSettings.NamedSlideShows.Count;$j -ge 1;$j--){
   if($taskPresentation.SlideShowSettings.NamedSlideShows.Item($j).Name -eq '5分钟汇报'){$taskPresentation.SlideShowSettings.NamedSlideShows.Item($j).Delete()}
  }
  $taskShow=$taskPresentation.SlideShowSettings.NamedSlideShows.Add('5分钟汇报',[object]$taskIds)
  $taskPresentation.SlideShowSettings.RangeType=3
  $taskPresentation.SlideShowSettings.SlideShowName='5分钟汇报'
  $taskPresentation.SlideShowSettings.AdvanceMode=1
  for($i=1;$i -le 48;$i++){$taskPresentation.Slides.Item($i).SlideShowTransition.Hidden= $(if($i -le 18){0}else{-1})}
  $taskPresentation.SaveAs((Join-Path $taskRoot '制作\candidate_show.pptx'),24)
  Write-Output 'CUSTOM_SHOW_SAVED_48_SLIDES_18_VISIBLE'
 } else {
  $taskPresentation=$taskApp.Presentations.Open((Join-Path $taskRoot '成品\01_人源动脉CD8_导师汇报_v2b_KEGG已补齐.pptx'),-1,0,0)
  $taskRender=Join-Path $taskRoot '制作\render'
  New-Item -ItemType Directory -Path $taskRender -Force | Out-Null
  for($i=1;$i -le 48;$i++){$taskPresentation.Slides.Item($i).Export((Join-Path $taskRender ('slide_{0:D2}.png' -f $i)),'PNG',1600,900)}
  $taskRange=$taskPresentation.PrintOptions.Ranges.Add(1,18)
  $taskPresentation.ExportAsFixedFormat((Join-Path $taskRoot '成品\04_主讲18页_KEGG已补齐.pdf'),2,2,0,1,1,0,$taskRange,4)
  Write-Output ('POWERPOINT_OPEN_AND_RENDER_OK version='+$taskApp.Version+' slides='+$taskPresentation.Slides.Count)
 }
} finally {
 if($null -ne $taskPresentation){$taskPresentation.Close();[void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskPresentation)}
 if($null -ne $taskApp){if($priorPowerPoint -eq 0 -and $taskApp.Presentations.Count -eq 0){$taskApp.Quit()};[void][Runtime.InteropServices.Marshal]::ReleaseComObject($taskApp)}
}
