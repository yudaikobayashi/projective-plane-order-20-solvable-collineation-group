# 陽性対照を順に(Idle、1 プロセスずつ)。結果は out\ctrl_<pattern>.summary に 1 行ずつ追記、済んだものは飛ばす。
param([string]$Pattern = 'ctrl_q8_h8_*')
$dir = Split-Path -Parent $MyInvocation.MyCommand.Path
$exe = Join-Path $dir 'target\release\indep50.exe'
$sum = Join-Path $dir ("out\" + ($Pattern -replace '[\*\?]', '') + '.summary')
$done = @{}
if (Test-Path $sum) { Get-Content $sum | ForEach-Object { $f = ($_ -split ' ')[1]; if ($f) { $done[$f] = 1 } } }
Get-ChildItem (Join-Path $dir 'cfg') -Filter ($Pattern + '.cfg') | Sort-Object Name | ForEach-Object {
  $cfg = $_.FullName; $real = $cfg -replace '\.cfg$', '.real'
  if ($done.ContainsKey($real)) { return }
  $tmp = Join-Path $dir 'out\ctrl_tmp.out'
  $p = Start-Process -FilePath $exe -ArgumentList @('ctrl', $cfg, $real) -WorkingDirectory $dir -RedirectStandardOutput $tmp -RedirectStandardError (Join-Path $dir 'out\ctrl_tmp.err') -NoNewWindow -PassThru
  try { $p.PriorityClass = 'Idle' } catch {}
  $p.WaitForExit()
  Get-Content $tmp | Where-Object { $_ -like 'CTRL*' } | Add-Content $sum
}
"finished $Pattern"
