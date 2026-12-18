# The heavy inputs of run200.log (the 10 with > 1e8 nodes): rebuild the group and N_i here and search with lift.exe.
# Only the columns (E11, E21) are taken from the author's columns(). n parallel jobs (argument). Results in heavy.log.
import sys, os, subprocess, threading
from concurrent.futures import ThreadPoolExecutor
T2 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # the author's folder (code/order200)
sys.path.insert(0, T2); cwd = os.getcwd(); os.chdir(T2)
import run200 as R
cs = R.cases()
logged = {}
for l in open('run200.log', encoding='utf-8'):
    k, r = l.rstrip('\n').split(' | ', 1); logged[k] = int(r.split('nodes ')[1].split()[0])
heavy = sorted([k for k, n in logged.items() if n > 1e8], key=lambda k: -logged[k])
want = {}
for name, el, mul, Ns, stab, z25, rs in cs:
    cols = R.columns(stab, z25, rs)
    for ci, c in enumerate(cols):
        if f'{name} C{ci}' in heavy: want[f'{name} C{ci}'] = c
os.chdir(cwd)
S = [(a, b) for a in range(4) for b in range(2)]; sid = {s: i for i, s in enumerate(S)}
sadd = lambda x, y: sid[((S[x][0] + S[y][0]) % 4, (S[x][1] + S[y][1]) % 2)]
OM = [sid[s] for s in [(0, 0), (2, 0), (0, 1), (2, 1)]]
def build(key):
    # parse the name 'Z5^2 λ=(l1),(l2) U=(u1),(u2) Ck'
    import re
    t = list(map(int, re.findall(r'-?\d+', key.split('λ=')[1])))
    l1, l2, u1, u2 = t[0:2], t[2:4], t[4:6], t[6:8]
    lam = lambda l, s: (l[0] * S[s][0] + 2 * l[1] * S[s][1]) % 4
    d = [(pow(2, lam(l1, s), 5), pow(2, lam(l2, s), 5)) for s in range(8)]
    el = [((a, b), s) for a in range(5) for b in range(5) for s in range(8)]; idx = {e: i for i, e in enumerate(el)}
    mul = lambda x, y: (((x[0][0] + d[x[1]][0] * y[0][0]) % 5, (x[0][1] + d[x[1]][1] * y[0][1]) % 5), sadd(x[1], y[1]))
    Ns = [[(((k * u[0]) % 5, (k * u[1]) % 5), w) for k in range(5) for w in OM] for u in (u1, u2)]
    for N in Ns: assert all(mul(a, b) in set(N) for a in N for b in N)
    E11, E21 = want[key]
    fn = f'heavy_in/{heavy.index(key)}.txt'
    with open(fn, 'w') as f:
        f.write('200 20\n' + '\n'.join(' '.join(str(idx[mul(a, b)]) for b in el) for a in el) + '\n')
        for N in Ns: f.write(' '.join(str(idx[x]) for x in N) + '\n')
        f.write('8\n' + ' '.join(str(e[1]) for e in el) + '\n' + ' '.join(map(str, E11)) + '\n' + ' '.join(map(str, E21)) + '\n')
    return fn
os.makedirs('heavy_in', exist_ok=True)
done = set()
if os.path.exists('heavy.log'):
    for l in open('heavy.log', encoding='utf-8'): done.add(l.split(' | ')[0])
L = threading.Lock()
def one(key):
    fn = build(key)
    r = subprocess.run(['./lift.exe', fn, '1'], capture_output=True, text=True, creationflags=(0x40 if os.name == 'nt' else 0)).stdout.strip().split('\n')[-1]
    with L:
        with open('heavy.log', 'a', encoding='utf-8') as f: f.write(f'{key} | independent {r} | author nodes {logged[key]} | {want[key]}\n')
n = int(sys.argv[1]) if len(sys.argv) > 1 else 1
with ThreadPoolExecutor(n) as ex: list(ex.map(one, [k for k in heavy if k not in done]))
