# run_geo.ps1 : geo.exe on enum2.txt in two halves, Idle priority. Re-running overwrites geo_0.log / geo_1.log (about 15 min each).
$here = Split-Path -Parent $MyInvocation.MyCommand.Path
$p0 = Start-Process -FilePath "$here\geo.exe" -ArgumentList "enum2.txt 0 13636" -WorkingDirectory $here -RedirectStandardOutput "$here\geo_0.log" -WindowStyle Hidden -PassThru
$p1 = Start-Process -FilePath "$here\geo.exe" -ArgumentList "enum2.txt 13636 27272" -WorkingDirectory $here -RedirectStandardOutput "$here\geo_1.log" -WindowStyle Hidden -PassThru
$p0.PriorityClass = 'Idle'; $p1.PriorityClass = 'Idle'
"$($p0.Id) $($p1.Id)" | Out-File "$here\geo_pids.txt" -Encoding ascii
