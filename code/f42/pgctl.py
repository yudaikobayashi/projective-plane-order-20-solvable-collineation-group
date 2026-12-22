# pgctl.py q p e labA : build the cell table of the pencil at c_0 in PG(2,q), q = 8 or 32, for the group
# Z_p ⋊ <Frobenius>, in the coordinates of LOG §2, and write it in the format of f42g (verify / task).
# Affine plane = GF(q^2), P = 0, L = line at infinity, tau = mult by zeta (order p), t = x^q, psi = x^4.
import sys
q, p, e, labA = map(int, sys.argv[1:5])
k2 = {8: 6, 32: 10}[q]
poly = {6: 0b1000011, 10: 0b10000001001}[k2]
N = q * q - 1
exp = [0] * (2 * N); log = {}
x = 1
for i in range(N):
    exp[i] = x; log[x] = i
    x <<= 1
    if x >> k2: x ^= poly
for i in range(N, 2 * N): exp[i] = exp[i - N]
assert len(log) == N
def mul(a, b): return 0 if a == 0 or b == 0 else exp[log[a] + log[b]]
def pw(a, n): return 0 if a == 0 else exp[(log[a] * n) % N]
def inv(a): return exp[(N - log[a]) % N]
F = [0] + [exp[(q + 1) * i] for i in range(q - 1)]
Fs = set(F); Fstar = F[1:]
zeta = exp[N // p]; omega = exp[N // 3]
def psi(a): return pw(a, 4)
def tt(a): return pw(a, q)
m = 0; a = F[2]
# order of psi on F*
z = Fstar[1]; y = psi(z); m = 1
while y != z: y = psi(y); m += 1
mu = 4 % p
# index Y_A' = F*
def index_orbits(elems):
    idx = {}; fixed = [v for v in elems if psi(v) == v]
    assert len(fixed) == 1
    idx[fixed[0]] = 0; nxt = 1
    for v in elems:
        if v in idx: continue
        w = v
        for s in range(m):
            idx[w] = nxt + s; w = psi(w)
        assert w == v
        nxt += m
    return idx
idxA = index_orbits(Fstar)
# lines through c_0 (direction 1), not A_0 = F: cosets a + F, a not in F
lines = {}
for a in range(1, q * q):
    if a in Fs: continue
    key = frozenset(a ^ f for f in F)
    lines[key] = 1
lines = list(lines); assert len(lines) == q - 1
nA = (p - 1) // 2
def cellA(line, i):
    zi = pw(zeta, i); r = [mul(x, inv(zi)) for x in line if mul(x, inv(zi)) in Fs]
    assert len(r) == 1; return r[0]
YB = set(mul(omega, f) for f in Fstar)
def cellB(line, i):
    zi = pw(zeta, i % p); r = [mul(x, inv(zi)) for x in line if mul(x, inv(zi)) in YB]
    assert len(r) == 1; return r[0]
def cellC(line, i):
    # (C,i,y) = zeta^i y^q, y in YB
    zi = pw(zeta, i % p); r = [tt(mul(x, inv(zi))) for x in line if tt(mul(x, inv(zi))) in YB]
    assert len(r) == 1; return r[0]
tab = {}
for ln in lines:
    A = [cellA(ln, j) for j in range(1, nA + 1)]
    for j in range(1, nA + 1): assert cellA(ln, p - j) == A[j - 1]      # palindrome
    B = []
    if e:
        B = [cellB(ln, i) for i in range(p)]
        for i in range(p): assert cellC(ln, i) == B[(-i) % p]            # gamma = beta o neg
    tab[ln] = (A, B)
# line index
if e:
    idxB = index_orbits(sorted(YB))
    lidx = {ln: idxB[tab[ln][1][0]] for ln in lines}
else:
    lidx = {ln: idxA[tab[ln][0][labA - 1]] for ln in lines}
assert sorted(lidx.values()) == list(range(q - 1))
rows = [None] * (q - 1)
for ln in lines:
    A, B = tab[ln]
    rows[lidx[ln]] = [idxA[v] for v in A] + ([idxB[v] for v in B] if e else [])
out = sys.argv[5]
with open(out, "w") as f:
    f.write(" ".join(str(v) for r in rows for v in r) + "\n")
    # partial states: keep line orbits 0..d
    for d in range(0, (q - 2) // m):
        keep = 1 + m * d
        f.write(" ".join(str(v if (i < keep or c == (nA if e else labA - 1)) else -1) for i, r in enumerate(rows) for c, v in enumerate(r)) + "\n")
print("q", q, "p", p, "mu", mu, "m", m, "e", e, "lines", q - 1, "written", out)
