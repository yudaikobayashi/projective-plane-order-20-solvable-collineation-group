# 使い方: powershell -ExecutionPolicy Bypass -File idle2.ps1 <exe> <outfile> <args...>   (Idle 優先度で起動し、終了まで待つ)
$exe = $args[0]
$out = $args[1]
$rest = $args[2..($args.Length-1)]
$p = Start-Process -FilePath $exe -ArgumentList $rest -NoNewWindow -PassThru -RedirectStandardOutput $out -RedirectStandardError ($out + '.err')
$p.PriorityClass = 'Idle'
"pid $($p.Id) $exe $rest" | Out-File -Append -Encoding utf8 (Join-Path $PSScriptRoot 'pids.txt')
$p.WaitForExit()
