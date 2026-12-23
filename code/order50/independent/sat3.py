# 行 3 の第 2 の検査: 1 組 (行1, 行2) ごとに CNF を作って CaDiCaL で解く(弱い形: セル内の差は全部違い Z に入らない)。
# 使い方: python sat3.py cfg pairs [max]   → 1 行ずつ "i SAT/UNSAT"
import sys, os, subprocess, tempfile
cfgp, pairsp = sys.argv[1], sys.argv[2]
MAX = int(sys.argv[3]) if len(sys.argv) > 3 else 10**9
CAD = r'C:\Users\yudai\.elan\toolchains\leanprover--lean4---v4.37.0-rc1\bin\cadical.exe'
t = open(cfgp).read().split()
p = 0; ng = 0; tab = []; W = []; Z = []; WP = []
while p < len(t):
    k = t[p]; p += 1
    if k == 'order': ng = int(t[p]); p += 1
    elif k == 'n': p += 1
    elif k == 'table':
        tab = [[int(t[p + i * ng + j]) for j in range(ng)] for i in range(ng)]; p += ng * ng
    elif k in ('W', 'Z', 'Wp', 'W3'):
        c = int(t[p]); v = [int(x) for x in t[p + 1:p + 1 + c]]; p += 1 + c
        if k == 'W': W = v
        elif k == 'Z': Z = v
        elif k == 'Wp': WP.append(v)
    elif k in ('blocks', 'w3count', 'auts'): p += 1
    elif k == 'aut': p += ng
    elif k == 'end': break
inv = [next(b for b in range(ng) if tab[a][b] == 0) for a in range(ng)]
nb = len(WP)
def cosets(S):
    c = [-1] * ng; k = 0
    for x in range(ng):
        if c[x] < 0:
            for s in S: c[tab[x][s]] = k
            k += 1
    return c, k
def bitsof(m): return [i for i in range(ng) if m >> i & 1]
class CNF:
    def __init__(s): s.n = 0; s.cl = []
    def var(s): s.n += 1; return s.n
    def amo(s, xs):  # sequential counter
        if len(xs) <= 4:
            for i in range(len(xs)):
                for j in range(i + 1, len(xs)): s.cl.append([-xs[i], -xs[j]])
            return
        r = [s.var() for _ in xs[:-1]]
        s.cl.append([-xs[0], r[0]])
        for i in range(1, len(xs) - 1):
            s.cl.append([-xs[i], r[i]]); s.cl.append([-r[i - 1], r[i]]); s.cl.append([-xs[i], -r[i - 1]])
        s.cl.append([-xs[-1], -r[-1]])
    def exo(s, xs): s.cl.append(list(xs)); s.amo(xs)
lines = open(pairsp).read().splitlines()
for li, l in enumerate(lines[:MAX]):
    l = l.split(';')[-1]
    a, b = l.split('|')
    r1 = [int(x, 16) for x in a.split()]; r2 = [int(x, 16) for x in b.split()]
    F = CNF()
    x = [[F.var() for h in range(ng)] for j in range(2 * nb)]
    for r in (r1, r2):
        for g in range(ng):
            F.exo([x[j][tab[d][g]] for j in range(2 * nb) for d in bitsof(r[j])])
    for bb in range(nb):
        c, k = cosets(WP[bb])
        for K in range(k):
            F.exo([x[j][h] for j in (2 * bb, 2 * bb + 1) for h in range(ng) if c[h] == K])
    zs = set(Z)
    for g in range(1, ng):
        prs = []
        for j in range(2 * nb):
            for h in range(ng):
                h2 = tab[h][g]
                if g in zs:
                    F.cl.append([-x[j][h], -x[j][h2]])
                else:
                    y = F.var(); F.cl.append([-x[j][h], -x[j][h2], y]); prs.append(y)
        if prs: F.amo(prs)
    fd, path = tempfile.mkstemp(suffix='.cnf'); os.close(fd)
    with open(path, 'w') as f:
        f.write(f'p cnf {F.n} {len(F.cl)}\n')
        for c in F.cl: f.write(' '.join(map(str, c)) + ' 0\n')
    pr = subprocess.run([CAD, '-q', path], capture_output=True, text=True)
    os.remove(path)
    res = 'SAT' if pr.returncode == 10 else ('UNSAT' if pr.returncode == 20 else f'ERR{pr.returncode}')
    print(li, res, flush=True)
