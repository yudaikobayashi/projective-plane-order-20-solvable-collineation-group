# Run lift.exe on all inputs/*.txt (Idle, 6 in parallel, resumable: finished cases are in run_rev.log).
# Usage: python run_rev.py [name prefix ...]
import subprocess, os, sys, time, glob
from concurrent.futures import ThreadPoolExecutor
import threading
LOCK = threading.Lock()
done = set()
if os.path.exists('run_rev.log'):
    for l in open('run_rev.log', encoding='utf-8'): done.add(l.split(' | ')[0])
names = [os.path.basename(f)[:-4] for f in sorted(glob.glob('inputs/*.txt'))]
pre = sys.argv[1:]
todo = [n for n in names if n not in done and (not pre or any(n.startswith(p) for p in pre))]
print('remaining', len(todo)); sys.stdout.flush()
def one(n):
    t = time.time()
    r = subprocess.run(['./lift.exe', f'inputs/{n}.txt', '1'], capture_output=True, text=True, creationflags=(0x40 if os.name == 'nt' else 0)).stdout.strip().split('\n')
    line = f'{n} | {r[-1]} | {time.time() - t:.0f}s' + ('' if r[-1].startswith('solutions 0 ') else ' | ' + r[0])
    with LOCK:
        with open('run_rev.log', 'a', encoding='utf-8') as f: f.write(line + '\n')
    return line
with ThreadPoolExecutor(6) as ex:
    for line in ex.map(one, todo): print(line); sys.stdout.flush()
