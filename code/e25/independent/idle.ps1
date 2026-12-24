# 使い方: powershell -File idle.ps1 <outfile> <args...>   (r25.exe を Idle 優先度で起動し、終了まで待つ)
$out = $args[0]
$rest = $args[1..($args.Length-1)]
$exe = Join-Path $PSScriptRoot 'r25\target\release\r25.exe'
$p = Start-Process -FilePath $exe -ArgumentList $rest -NoNewWindow -PassThru -RedirectStandardOutput $out -RedirectStandardError ($out + '.err')
$p.PriorityClass = 'Idle'
"pid $($p.Id)" | Out-File -Append -Encoding utf8 (Join-Path $PSScriptRoot 'pids.txt')
$p.WaitForExit()
