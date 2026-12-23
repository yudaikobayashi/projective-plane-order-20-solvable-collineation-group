# 使い方: run_idle.ps1 -Exe path -ArgList "..." -Out file [-Wait]
param([string]$Exe, [string]$ArgList, [string]$Out, [switch]$Wait)
$p = Start-Process -FilePath $Exe -ArgumentList $ArgList -WorkingDirectory $PSScriptRoot -RedirectStandardOutput $Out -RedirectStandardError ($Out + '.err') -PassThru -WindowStyle Hidden
$p.PriorityClass = 'Idle'
Add-Content -Path (Join-Path $PSScriptRoot 'pids.txt') -Value ("{0} {1} {2} {3}" -f (Get-Date -Format 'MM-dd HH:mm'), $p.Id, $Exe, $ArgList)
if ($Wait) { $p.WaitForExit() } else { "started $($p.Id)" }
