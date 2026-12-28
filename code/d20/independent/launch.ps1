# launch.ps1 enum | runa | runb : (re)start the four parts; each part resumes from its log, a part already running is refused by its lock
# needs recheck_d20.exe in this folder, and for runb the file ../d20.reps of Program 1; the logs go to out/
param([string]$What)
$D = Split-Path -Parent $MyInvocation.MyCommand.Path
New-Item -ItemType Directory -Force "$D\out" | Out-Null
foreach($p in 0..3){
  if($What -eq 'enum'){ $c="enum D20 out/d20 $p 4" }
  if($What -eq 'runa'){ $c="run D20 out/d20.reps 0 $p 4 out/a$p.log" }
  if($What -eq 'runb'){ $c="run ../groups/d20.txt ../d20.reps 1 $p 4 out/b$p.log" }
  $r = Start-Process -FilePath "$D\recheck_d20.exe" -ArgumentList $c -WorkingDirectory $D -WindowStyle Hidden -RedirectStandardOutput "$D\out\$What$p.txt" -PassThru
  $r.PriorityClass = 'Idle'
  "part $p pid $($r.Id)"
}
