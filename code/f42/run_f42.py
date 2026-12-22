# run_f42.py part nparts : runs f42.exe task enum1.txt i 2 for i = part mod nparts, Idle priority, resumable (f42_tasks.log)
import sys, os, subprocess, ctypes
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
part, nparts = int(sys.argv[1]), int(sys.argv[2])
exe = sys.argv[3] if len(sys.argv) > 3 else "f42.exe"
enumfile = sys.argv[4] if len(sys.argv) > 4 else "enum1.txt"
log = sys.argv[5] if len(sys.argv) > 5 else "f42_tasks.log"
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
n = sum(1 for _ in open(enumfile))
done = set()
if os.path.exists(log):
    for line in open(log):
        w = line.split()
        if len(w) > 1 and w[0] == "task": done.add(int(w[1]))
for i in range(n):
    if i % nparts != part or i in done: continue
    out = subprocess.run([os.path.join(here, exe), "task", enumfile, str(i), "2"], capture_output=True, text=True).stdout
    with open(log, "a") as f:
        f.write(out if out.endswith("\n") else out + "\n")
