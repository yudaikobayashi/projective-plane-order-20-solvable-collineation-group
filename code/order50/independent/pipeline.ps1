# 1 つの型を 行1 → 対称で割る → 行2 → 行3(弱) と順に(Idle、1 プロセスずつ)。どの段も再開可能。
# 使い方: pipeline.ps1 t22_a2
param([string]$T)
$dir = Split-Path -Parent $MyInvocation.MyCommand.Path
Set-Location $dir
$exe = Join-Path $dir 'target\release\indep50.exe'
function Invoke-Step([string]$log, [string[]]$a) {
  $p = Start-Process -FilePath $exe -ArgumentList $a -WorkingDirectory $dir -RedirectStandardOutput ("out\" + $log + '.log') -RedirectStandardError ("out\" + $log + '.err') -NoNewWindow -PassThru
  try { $p.PriorityClass = 'Idle' } catch {}
  Add-Content -Path (Join-Path $dir 'pids.txt') -Value ("{0} {1} {2} {3}" -f $p.Id, (Get-Date -Format s), $log, ($a -join ' '))
  $p.WaitForExit()
  Get-Content ("out\" + $log + '.log') | Add-Content ("out\" + $T + '.pipeline')
}
$cfg = "cfg\$T.cfg"
if (-not (Test-Path "out\$T.rows1.ok")) { Invoke-Step "row1_$T" @('row1', $cfg, "out\$T.rows1"); if ((Get-Content "out\row1_$T.log") -match 'ROW1') { 'ok' | Set-Content "out\$T.rows1.ok" } }
if (-not (Test-Path "out\$T.reps.ok")) { Invoke-Step "row1sym_$T" @('row1sym', $cfg, "out\$T.rows1", "out\$T.reps"); if ((Get-Content "out\row1sym_$T.log") -match 'ROW1SYM') { 'ok' | Set-Content "out\$T.reps.ok" } }
Invoke-Step "row2_$T" @('row2', $cfg, "out\$T.reps", "out\$T.pairs")
Invoke-Step "row3_$T" @('row3', $cfg, "out\$T.pairs")
"pipeline $T finished" | Add-Content ("out\" + $T + '.pipeline')
