# start (or resume) the 4 production processes in the background (dprod.exe sets itself to Idle priority)
# needs dprod.exe and d20.reps (see README.md) in this folder; the logs go to out/
$d = Split-Path -Parent $MyInvocation.MyCommand.Path
New-Item -ItemType Directory -Force "$d\out" | Out-Null
if (Test-Path "$d\out\STOP") { Remove-Item "$d\out\STOP" }
foreach ($p in 0..3) {
  # a part that is already running holds out\partN.lock, and the second copy exits at once (code 4)
  $r = Start-Process -FilePath "$d\dprod.exe" -ArgumentList 'run',"$d\groups\d20.txt","$d\d20.reps","$d\out","$p",'4' -WorkingDirectory $d -WindowStyle Hidden -PassThru
  "part $p pid $($r.Id)"
}
