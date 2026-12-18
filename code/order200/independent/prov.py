# Does every line of run200.log come out again with the inputs of the current (corrected) run200.py and rds3.exe? Compare node counts.
# Inputs from the author's cases()/columns()/base(); runs the author's rds3.exe at Idle (5 in parallel). Results in prov.log.
import sys, os, subprocess, threading
from concurrent.futures import ThreadPoolExecutor
T2 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # the author's folder (code/order200)
sys.path.insert(0, T2); cwd = os.getcwd(); os.chdir(T2)
import run200 as R
cs = R.cases(); os.chdir(cwd)
logged = {}
for l in open(T2 + '/run200.log', encoding='utf-8'):
    k, r = l.rstrip('\n').split(' | ', 1); logged[k] = r
lim = float(sys.argv[1]); extra = set(sys.argv[2:])
jobs = []
os.makedirs('prov_in', exist_ok=True)
os.chdir(T2)
for name, el, mul, Ns, stab, z25, rs in cs:
    cols = R.columns(stab, z25, rs); b = None
    for ci, (E11, E21) in enumerate(cols):
        key = f'{name} C{ci}'
        n = int(logged[key].split('nodes ')[1].split()[0])
        if n <= lim or key in extra:
            if b is None: b = R.base(el, mul, Ns)
            fn = f'{cwd}/prov_in/{len(jobs)}.txt'
            open(fn, 'w').write(b + '1\n' + ' '.join(map(str, E11)) + '\n' + ' '.join(map(str, E21)) + '\n')
            jobs.append((key, fn, E11, E21))
os.chdir(cwd)
print('lines to compare', len(jobs), '/', len(logged)); sys.stdout.flush()
L = threading.Lock(); bad = [0]
def one(j):
    key, fn, E11, E21 = j
    r = subprocess.run([T2 + '/rds3.exe', fn, '1'], capture_output=True, text=True, creationflags=(0x40 if os.name == 'nt' else 0)).stdout.strip().split('\n')[-1]
    same = r == logged[key].split(' ; ')[0]
    with L:
        if not same: bad[0] += 1
        with open('prov.log', 'a', encoding='utf-8') as f: f.write(f'{key} | recomputed {r} | logged {logged[key]} | {"match" if same else "MISMATCH"} | {E11} {E21}\n')
with ThreadPoolExecutor(5) as ex: list(ex.map(one, jobs))
print('mismatches', bad[0])
