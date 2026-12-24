# run3.ps1 : finish the unsettled classes (resumable; rerun the same script after any interruption).
# pass 1: chunks 11..15 with the 3M-node cap (logs main_k.log, resumes from the log)
# pass 2: the classes still unsettled, cap 30M (logs p2_b<w>.log)
# pass 3: the classes still unsettled, no cap (logs p2_c<w>.log)
$d = $PSScriptRoot   # this directory; t31r_v9.exe is the release build of t31r (RUSTFLAGS="-C target-cpu=native" cargo build --release)
$exe = "$d\t31r_v9.exe"
Set-Location $d
function Run-Jobs($jobs) {
  $ps = @()
  foreach ($j in $jobs) {
    $p = Start-Process -PassThru -NoNewWindow -FilePath $exe -ArgumentList $j.args -RedirectStandardError $j.err
    $p.PriorityClass = 'Idle'; $ps += $p
  }
  foreach ($p in $ps) { $p.WaitForExit() }
}
function Split-List($src, $prefix, $skip) {
  $lines = Get-Content $src | Where-Object { $_.Trim() -ne "" -and -not $skip.Contains(($_ -split '\s+')[0]) }
  for ($w = 0; $w -lt 4; $w++) {
    $part = @(); for ($i = $w; $i -lt $lines.Count; $i += 4) { $part += $lines[$i] }
    [IO.File]::WriteAllLines("$d\${prefix}_$w.txt", [string[]]$part)
  }
  return $lines.Count
}
# pass 1
Add-Content "$d\run3.log" "pass1 start $(Get-Date)"
$jobs = @()
foreach ($kk in "11","12","13","14") { $jobs += @{ args = @("run","$d\chunk_$kk.txt","0","5692","$d\main_$kk.log","X","1","3000000"); err = "$d\main_$kk.err" } }
Run-Jobs $jobs
Run-Jobs @(@{ args = @("run","$d\chunk_15.txt","0","5692","$d\main_15.log","X","1","3000000"); err = "$d\main_15.err" })
# pass 2
python plan2.py p3.txt | Add-Content "$d\run3.log"
$skip = New-Object 'System.Collections.Generic.HashSet[string]'
Get-ChildItem "$d\p2_b*.log" -ErrorAction SilentlyContinue | ForEach-Object { Get-Content $_ | ForEach-Object { $v = $_ -split '\s+'; if ($v[0] -eq "ABORT") { [void]$skip.Add($v[1]) } } }
$n = Split-List "$d\p3.txt" "p3" $skip
Add-Content "$d\run3.log" "pass2 start $(Get-Date) classes $n"
$jobs = @(); for ($w = 0; $w -lt 4; $w++) { $jobs += @{ args = @("run","$d\p3_$w.txt","0","5692","$d\p2_b$w.log","X","1","30000000"); err = "$d\p2_b$w.err" } }
Run-Jobs $jobs
# pass 3
python plan2.py p4.txt | Add-Content "$d\run3.log"
$n = Split-List "$d\p4.txt" "p4" (New-Object 'System.Collections.Generic.HashSet[string]')
Add-Content "$d\run3.log" "pass3 start $(Get-Date) classes $n"
$jobs = @(); for ($w = 0; $w -lt 4; $w++) { $jobs += @{ args = @("run","$d\p4_$w.txt","0","5692","$d\p2_c$w.log","X","1"); err = "$d\p2_c$w.err" } }
Run-Jobs $jobs
python plan2.py | Add-Content "$d\run3.log"
Add-Content "$d\run3.log" "all done $(Get-Date)"
