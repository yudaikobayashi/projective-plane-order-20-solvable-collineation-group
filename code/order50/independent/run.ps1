# Idle 優先度で indep50.exe を起動し、PID を pids.txt に記録する。
# 使い方: run.ps1 <logname> <args...>   (-Wait を最初に付けると終了を待つ)
param([switch]$Wait, [string]$Log, [Parameter(ValueFromRemainingArguments=$true)][string[]]$Rest)
$dir = Split-Path -Parent $MyInvocation.MyCommand.Path
$exe = Join-Path $dir 'target\release\indep50.exe'
$out = Join-Path $dir ("out\" + $Log + '.log')
$err = Join-Path $dir ("out\" + $Log + '.err')
$p = Start-Process -FilePath $exe -ArgumentList $Rest -WorkingDirectory $dir -RedirectStandardOutput $out -RedirectStandardError $err -NoNewWindow -PassThru
try { $p.PriorityClass = 'Idle' } catch {}
Add-Content -Path (Join-Path $dir 'pids.txt') -Value ("{0} {1} {2} {3}" -f $p.Id, (Get-Date -Format s), $Log, ($Rest -join ' '))
if ($Wait) { $p.WaitForExit(); Get-Content $out; Get-Content $err | Select-Object -Last 20 }
else { "started $($p.Id)" }
