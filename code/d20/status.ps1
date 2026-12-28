$d = Split-Path -Parent $MyInvocation.MyCommand.Path
& "$d\dprod.exe" status "$d\out"
Get-CimInstance Win32_Process -Filter "Name='dprod.exe'" | Where-Object { $_.CommandLine -match ' run ' } | ForEach-Object { "running pid $($_.ProcessId) part $(($_.CommandLine.Trim() -split ' ')[-2]) cpu $([math]::Round(($_.KernelModeTime+$_.UserModeTime)/1e7)) s" }
