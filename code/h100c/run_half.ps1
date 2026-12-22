# runs the remaining half-array cases, two at a time, Idle priority; skips finished ones (resumable per case)
Set-Location $PSScriptRoot
$cases = @(
 @('E','4','4','1','0','inv'),
 @('E','1','4','1','0','dicuc'),
 @('E','1','4','0','1','dicui'),
 @('E','1','4','1','1','dicw'),
 @('C','1','z50'),
 @('C','24','d50'))
$running = @()
foreach($c in $cases){
  $tag = $c[-1]
  if((Test-Path "half_$tag.log") -and (Select-String -Path "half_$tag.log" -Pattern 'RESULT' -Quiet)){ continue }
  while(($running | Where-Object { -not $_.HasExited }).Count -ge 2){ Start-Sleep 5 }
  $p = Start-Process -FilePath .\half.exe -ArgumentList $c -RedirectStandardOutput "half_$tag.log" -RedirectStandardError "half_$tag.err" -PassThru -WindowStyle Hidden
  $p.PriorityClass = 'Idle'
  $running += $p
}
while(($running | Where-Object { -not $_.HasExited }).Count -gt 0){ Start-Sleep 5 }
