# worker.ps1 : take the next unclaimed chunk (claim_<k> file), run the bitset stage-A search (t31r, Idle), repeat.
# Resumable: main_<k>.log has one line per class; to restart, delete the claim files of chunks without an END line.
$d = $PSScriptRoot   # this directory; t31r_v9.exe is the release build of t31r
for ($k = 0; $k -lt 16; $k++) {
  $kk = "{0:D2}" -f $k
  try { New-Item -ItemType File -Path "$d\claim_$kk" -ErrorAction Stop | Out-Null } catch { continue }
  $p = Start-Process -PassThru -NoNewWindow -FilePath "$d\t31r_v9.exe" -ArgumentList "run","$d\chunk_$kk.txt","0","5692","$d\main_$kk.log","X","1","3000000" -RedirectStandardError "$d\main_$kk.err"
  $p.PriorityClass = 'Idle'
  $p.WaitForExit()
}
Add-Content "$d\workers.done" "worker done $(Get-Date)"
