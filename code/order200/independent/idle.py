# Usage: python idle.py out.log cmd args...  (runs at Idle priority 0x40 on Windows, stdout to out.log)
import subprocess, sys, os
os.environ["PYTHONIOENCODING"] = "utf-8"
with open(sys.argv[1], 'w', encoding='utf-8') as f:
    p = subprocess.run(sys.argv[2:], stdout=f, stderr=subprocess.STDOUT, creationflags=(0x40 if os.name == 'nt' else 0))
sys.exit(p.returncode)
