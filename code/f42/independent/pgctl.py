"""
Control: PG(2,32) with Z11 x| Z10 (tau = multiplication by an element of order 11 of GF(1024) on GF(1024)+GF(32),
kappa = Frobenius z->z^2, w->w^2).  Build the real plane, derive c,d,e,A0,B, the labels, and the array
in the coordinates of model.py, then check every condition directly.
"""
import sys, json, random
NN = int(sys.argv[1]) if len(sys.argv) > 1 else 32
from model import Model, check_array

if NN == 32:
    POLY, DEG, PP, GG, QQ = 0b100101, 5, 11, None, 5   # x^5+x^2+1
else:
    POLY, DEG, PP, GG, QQ = 0b1011, 3, 3, None, 1      # x^3+x+1, n = 8
F = 1 << DEG
def gmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a & F: a ^= POLY
    return r
MUL = [[gmul(a, b) for b in range(F)] for a in range(F)]
INV = [0] + [next(b for b in range(1, F) if MUL[a][b] == 1) for a in range(1, F)]
def tr(a):
    s, x = 0, a
    for _ in range(DEG):
        s ^= x; x = MUL[x][x]
    return s
BETA = next(b for b in range(1, F) if tr(b) == 1)
# GF(1024) = GF(32)[w], w^2 = w + BETA
def emul(x, y):
    (a, b), (c, d) = x, y
    bd = MUL[b][d]
    return (MUL[a][c] ^ MUL[bd][BETA], MUL[a][d] ^ MUL[b][c] ^ bd)
def epow(x, e):
    r = (1, 0)
    while e:
        if e & 1: r = emul(r, x)
        x = emul(x, x); e >>= 1
    return r

def norm(v):
    for c in v:
        if c:
            i = INV[c]; return tuple(MUL[i][t] for t in v)
pts = sorted({norm((a, b, c)) for a in range(F) for b in range(F) for c in range(F) if (a, b, c) != (0, 0, 0)})
pid = {v: i for i, v in enumerate(pts)}
NP = len(pts); assert NP == NN * NN + NN + 1
def dot(u, v):
    return MUL[u[0]][v[0]] ^ MUL[u[1]][v[1]] ^ MUL[u[2]][v[2]]
lines = [frozenset(pid[x] for x in pts if dot(l, x) == 0) for l in pts]
lid = {l: i for i, l in enumerate(lines)}
assert all(len(l) == NN + 1 for l in lines)

random.seed(1)
while True:
    mu = (random.randrange(F), random.randrange(F))
    if mu == (0, 0): continue
    lam = epow(mu, (F * F - 1) // PP)
    if lam != (1, 0) and epow(lam, PP) == (1, 0): break
def tau_v(v):
    z = emul(lam, (v[0], v[1])); return norm((z[0], z[1], v[2]))
def kap_v(v):
    z1, z2, w = v
    if NN == 32:   # Frobenius z -> z^2 on GF(1024), w -> w^2
        s2 = MUL[z2][z2]
        return norm((MUL[z1][z1] ^ MUL[s2][BETA], s2, MUL[w][w]))
    # n = 8: kappa = conjugation z -> z^8 of GF(64) over GF(8) (order 2 = p-1), w -> w.  (x+yw)^8 = x + y w^8, w^8 = w + 1
    return norm((z1 ^ z2, z2, w))
tau = [pid[tau_v(v)] for v in pts]
kap = [pid[kap_v(v)] for v in pts]
def comp(f, g): return [f[g[i]] for i in range(NP)]
def pw(f, e):
    r = list(range(NP))
    for _ in range(e): r = comp(f, r)
    return r
def onlines(f): return [lid[frozenset(f[x] for x in l)] for l in lines]
p, n = PP, NN
# group checks
assert pw(tau, p) == list(range(NP)) and pw(kap, p - 1) == list(range(NP)) and pw(kap, (p - 1) // 2) != list(range(NP))
ktk = comp(comp(kap, tau), pw(kap, p - 2))
g = next(e for e in range(1, p) if pw(tau, e) == ktk)
print('kappa tau kappa^-1 = tau^%d' % g)
t = pw(kap, (p - 1) // 2); psi = pw(kap, 2)
tl, psil, taul = onlines(t), onlines(psi), onlines(tau)
P = [x for x in range(NP) if tau[x] == x]; assert len(P) == 1; P = P[0]
L = [l for l in range(NP) if taul[l] == l]; assert len(L) == 1; L = L[0]
assert P not in lines[L]
# elation t: centre c with all lines through c fixed
c = [x for x in range(NP) if all(tl[l] == l for l in range(NP) if x in lines[l])]; assert len(c) == 1; c = c[0]
corb = {pw(tau, k)[c] for k in range(p)}
fixt = [x for x in range(NP) if t[x] == x]
a = lid[frozenset(fixt)] if len(fixt) == NN + 1 else None
assert a is not None and c in lines[L] and P in lines[a] and c in lines[a]
fixpsi = [x for x in range(NP) if psi[x] == x]
print('fixed points: tau 1, t', len(fixt), 'psi', len(fixpsi))
assert len(fixpsi) == (7 if NN == 32 else NP)  # Fano type (n=32); psi = 1 (n=8)
dl = [x for x in fixpsi if x in lines[L] and x not in corb]; d = dl[0]; e = t[d]; assert e in dl and e != d
assert e not in {pw(tau, k)[d] for k in range(p)}  # d, e in different tau-orbits
def line_through(x, y): return next(l for l in range(NP) if x in lines[l] and y in lines[l])
Pd, Pe = line_through(P, d), line_through(P, e)
A0 = [x for x in lines[a] if x not in (P, c) and kap[x] == x]; assert len(A0) == (1 if NN == 32 else NN - 1); A0 = A0[0]
B = [x for x in lines[Pd] if x not in (P, d) and psi[x] == x]; assert len(B) == (1 if NN == 32 else NN - 1); B = B[0]
q = QQ
def labels(line, fixed, excl):
    lab = {fixed: 0}; nxt = 1
    for x in sorted(lines[line]):
        if x in excl or x in lab: continue
        y = x
        for j in range(q):
            lab[y] = nxt + j; y = psi[y]
        assert y == x
        nxt += q
    assert nxt == n - 1
    return lab
alab = labels(a, A0, (P, c)); blab = labels(Pd, B, (P, d))
alpha = {u: x for x, u in alab.items()}; beta = {u: x for x, u in blab.items()}
M = Model(n, p, g)
# point -> (column, label)
pc = {}
for k in range(p):
    tk = pw(tau, k)
    for u in range(n - 1):
        pc[tk[alpha[u]]] = (('A', k), u)
        pc[tk[beta[u]]] = (('D', k), u)
        pc[tk[t[beta[u]]]] = (('E', k), u)
assert len(pc) == 3 * p * (n - 1)
rows = []
for v in range(n - 1):
    r = line_through(c, beta[v])
    row = [None] * len(M.cols)
    for x in lines[r]:
        if x == c: continue
        col, u = pc[x]
        assert col != ('A', 0)
        row[M.ci[col]] = u
    rows.append(row)
bad = check_array(M, rows)
print('PG(2,%d) array: violations =' % NN, len(bad), bad[:5])
json.dump({'g': g, 'rows': rows}, open('pg%d_array.json' % NN, 'w'))
open('pg%d_rows.txt' % NN, 'w').write(''.join(' '.join(map(str, r)) + '\n' for r in rows))
