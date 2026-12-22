# Resumable runner for row-0 class 28 (Knuth ~1.7e10 nodes), split into K pieces with zpsi SPLIT=k/K/D (LOG.md section 6).
# Piece k is done when t28/piece_k.txt has a "task 28 nodes" line.  Usage: python -I run28.py worker W
import os, subprocess, sys
K, D = 64, 4
w, W = int(sys.argv[1]), int(sys.argv[2])
here = os.path.dirname(os.path.abspath(__file__))
os.makedirs(os.path.join(here, 't28'), exist_ok=True)
for k in range(w, K, W):
    out = os.path.join(here, 't28', 'piece_%d.txt' % k)
    if os.path.exists(out) and any(l.startswith('task 28 nodes') for l in open(out)):
        continue
    env = dict(os.environ, FANO='1', VSYM='1', ZCOL='1', TASKS='28:28', SPLIT='%d/%d/%d' % (k, K, D))
    env.pop('ONLY1', None)
    with open(out, 'w') as f:
        subprocess.run([os.path.join(here, 'zpsi.exe'), '21', '4', '1'], stdout=f, stderr=subprocess.DEVNULL, env=env,
                       creationflags=0x40)  # IDLE_PRIORITY_CLASS
