# (Z4xZ4):Z3 stage 1.  Idle priority, 2 processes, resumable (a4std_<first>_<last>.ck)
Set-Location $PSScriptRoot
$ranges = @(@(0,2918), @(2918,5836))
foreach ($r in $ranges) {
  $log = "a4std_$($r[0])_$($r[1]).log"
  $p = Start-Process -FilePath ".\a4std.exe" -ArgumentList "real",$r[0],$r[1] -RedirectStandardOutput $log -RedirectStandardError "$log.err" -WindowStyle Hidden -PassThru
  $p.PriorityClass = 'Idle'
  "$($p.Id)" | Out-File -Append -Encoding ascii a4std_pids.txt
}
