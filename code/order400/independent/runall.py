# Independent recomputation: exhaustive search of the 396 (G, N, E) of cases.json with rdsrev.exe. Resumable (runall.log). Idle priority.
import json, os, sys, subprocess, itertools
from concurrent.futures import ThreadPoolExecutor
C = json.load(open('cases.json'))
Sel = [(a, b) for a in range(4) for b in range(4)]; sid = {s: i for i, s in enumerate(Sel)}
Om = [(0, 0), (2, 0), (0, 2), (2, 2)]
def mm(A, B): return ((A[0]*B[0]+A[1]*B[2]) % 5, (A[0]*B[1]+A[1]*B[3]) % 5, (A[2]*B[0]+A[3]*B[2]) % 5, (A[2]*B[1]+A[3]*B[3]) % 5)
def mpow(A, k):
    R = (1, 0, 0, 1)
    for _ in range(k): R = mm(R, A)
    return R
jobs = []
def build(kind, ph, U):
    if kind == 'Z25':
        act = lambda s, p: pow(ph[0], s[0], 25) * pow(ph[1], s[1], 25) * p % 25
        Pel = list(range(25)); padd = lambda x, y: (x + y) % 25
        Ul = [0, 5, 10, 15, 20]
    else:
        A, B = tuple(ph[0]), tuple(ph[1])
        def act(s, p):
            Mt = mm(mpow(A, s[0]), mpow(B, s[1])); x, y = p
            return ((Mt[0]*x + Mt[1]*y) % 5, (Mt[2]*x + Mt[3]*y) % 5)
        Pel = [(a, b) for a in range(5) for b in range(5)]; padd = lambda x, y: ((x[0]+y[0]) % 5, (x[1]+y[1]) % 5)
        Ul = [tuple(v) for v in C['lines'][U]]
    pid = {p: i for i, p in enumerate(Pel)}
    el = [(p, s) for p in Pel for s in Sel]; ix = {x: 16 * pid[x[0]] + sid[x[1]] for x in el}
    order = sorted(el, key=lambda x: ix[x])
    T = [[ix[(padd(x[0], act(x[1], y[0])), ((x[1][0]+y[1][0]) % 4, (x[1][1]+y[1][1]) % 4))] for y in order] for x in order]
    N = [ix[(u, w)] for u in Ul for w in Om]
    return T, N
groups = {}
for ph, e in C['Z25']:
    key = f'Z25 phi={ph}'; groups.setdefault(key, ('Z25', ph, None, []))[3].append(e)
for ph, U, e in C['Z52']:
    key = f'Z5^2 phi={ph} U={U}'; groups.setdefault(key, ('Z52', ph, U, []))[3].append(e)
print('(G,N):', len(groups), ' (G,N,E):', sum(len(v[3]) for v in groups.values())); sys.stdout.flush()
done = {}
if os.path.exists('runall.log'):
    for l in open('runall.log', encoding='utf-8'): k, r = l.rstrip('\n').split(' | '); done[k] = r
os.makedirs('in', exist_ok=True)
tasks = []
for gi, (key, (kind, ph, U, es)) in enumerate(groups.items()):
    T, N = build(kind, ph, U)
    base = '400\n' + '\n'.join(' '.join(map(str, r)) for r in T) + f'\n20 ' + ' '.join(map(str, N)) + '\n16\n' + ' '.join(str(i % 16) for i in range(400)) + '\n'
    for e in es:
        k = f'{key} E{e}'
        if k in done: continue
        E = C['Ecls'][e]; s0 = max(range(16), key=lambda s: E[s])
        path = f'in/g{gi}_e{e}.txt'
        open(path, 'w').write(base + ' '.join(map(str, E)) + f'\n{s0}\n')
        tasks.append((k, path))
if len(sys.argv) > 1 and sys.argv[1] == 'only':
    tasks = [t for t in tasks if sys.argv[2] in t[0]][:int(sys.argv[3])]
print('remaining', len(tasks)); sys.stdout.flush()
def work(t):
    k, path = t
    r = subprocess.run(['./rdsrev.exe', path, '0'], capture_output=True, text=True, creationflags=0x40).stdout.strip().split('\n')
    with open('runall.log', 'a', encoding='utf-8') as f: f.write(k + ' | ' + r[-1] + '\n')
    os.remove(path)
    return k, r[-1]
W = int(os.environ.get('WORKERS', '14'))
with ThreadPoolExecutor(W) as ex:
    for k, r in ex.map(work, tasks): print(k, '|', r); sys.stdout.flush()
ls = open('runall.log', encoding='utf-8').read().strip().split('\n')
print('total', len(ls), ' with solutions != 0:', sum('solutions 0 ' not in l for l in ls))
