# run_g.py part nparts ORD enumfile logfile startOrbit params... : f42g.exe <params> task enumfile i startOrbit, Idle priority, resumable
import sys, os, subprocess, ctypes
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
part, nparts = int(sys.argv[1]), int(sys.argv[2])
ordm, enumfile, log, so = sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
params = sys.argv[7:]
here = os.path.dirname(os.path.abspath(__file__)); os.chdir(here)
env = dict(os.environ); env["ORD"] = ordm
n = sum(1 for _ in open(enumfile))
done = set()
if os.path.exists(log):
    for line in open(log):
        w = line.split()
        if len(w) > 1 and w[0] == "task": done.add(int(w[1]))
for i in range(n):
    if i % nparts != part or i in done: continue
    out = subprocess.run([os.path.join(here, "f42g.exe")] + params + ["task", enumfile, str(i), so], capture_output=True, text=True, env=env).stdout
    with open(log, "a") as f:
        f.write(out if out.endswith("\n") else out + "\n")
