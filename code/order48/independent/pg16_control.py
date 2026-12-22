# pg16_control.py — PG(2,16) with H = <T_b, Omega, M_a> = (Z4xZ4):Z3 (LOG.md §2).
# Builds the 4 x 16 array of the A4 model from the real plane, in the label conventions of rk48.rs,
# checks E_u by geometry (shared line classes) and by labels, and writes pg16_array.txt.
import itertools

def fmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a & 16: a ^= 0b10011
    return r
F = range(16)
inv = {a: next(b for b in F if fmul(a, b) == 1) for a in F if a}
def fdiv(a, b): return fmul(a, inv[b])
g = 2
w = 1
for _ in range(5): w = fmul(w, g)
F4 = sorted({0, 1, w, fmul(w, w)})
assert len(F4) == 4 and all(fmul(a, b) in F4 for a in F4 for b in F4)
om = w
theta = 2
assert theta not in F4
W = sorted({fmul(theta, x) for x in F4})
def ycls(y): return min(y ^ x for x in W)

# K elements (a, b): x -> a x + b on F4; lift F(x,y) = (a x + b, a^2 y + theta b a x)
Kg = [(a, b) for a in F4 if a for b in F4]
def lift(k, P):
    a, b = k; x, y = P
    return (fmul(a, x) ^ b, fmul(fmul(a, a), y) ^ fmul(fmul(theta, b), fmul(a, x)))
def kmul(k1, k2):  # k1 o k2
    a1, b1 = k1; a2, b2 = k2
    return (fmul(a1, a2), fmul(a1, b2) ^ b1)
def kinv(k):
    a, b = k; ai = inv[a]
    return (ai, fmul(ai, b))
# labels of F4 points: 0:1, 1:om, 2:om^2, 3:0
lab = [1, om, fmul(om, om), 0]
def perm_of(k):
    a, b = k
    return tuple(lab.index(fmul(a, lab[x]) ^ b) for x in range(4))
# rk48 indexing of A4
def parity(p): return sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2
perms = [p for p in itertools.product(range(4), repeat=4) if len(set(p)) == 4 and parity(p) == 0]
pidx = {p: i for i, p in enumerate(perms)}
kidx = {k: pidx[perm_of(k)] for k in Kg}
assert len(set(kidx.values())) == 12
def comp(p, q): return tuple(p[q[x]] for x in range(4))
for k1 in Kg:
    for k2 in Kg:
        assert perm_of(kmul(k1, k2)) == comp(perm_of(k1), perm_of(k2))
idxk = {v: k for k, v in kidx.items()}
rho_p = (1, 2, 0, 3); rho = idxk[pidx[rho_p]]
assert rho == (om, 0)
P = [(1, 0), rho, kmul(rho, rho)]
# rk48 cosets
cos = {}; reps = []
for i in range(12):
    k = idxk[i]
    if k not in cos:
        c = len(reps); reps.append(k)
        for pp in P: cos[kmul(k, pp)] = c

# geometry: line classes = (slope m, ycls(intercept)) for y = m x + k
def line_img(k, m, c):
    P1 = lift(k, (0, c)); P2 = lift(k, (1, m ^ c))
    m2 = fdiv(P1[1] ^ P2[1], P1[0] ^ P2[0])
    c2 = P1[1] ^ fmul(m2, P1[0])
    return (m2, c2)
def lcls_img(k, Y):
    m, c = Y
    m2, c2 = line_img(k, m, c)
    return (m2, ycls(c2))
def pcls_img(k, X):
    x, y = lift(k, X); return (x, ycls(y))
def slope_img(k, m):
    return lcls_img(k, (m, 0))[0]
# point classes: (x, ycls)
x0 = theta  # base C-line x = theta, not in F4 -> regular C-orbit
assert x0 not in F4
levels = sorted({ycls(y) for y in F})
X = [(x0, yc) for yc in levels]
assert len(X) == 4
def incident(Xc, Y):
    x, yc = Xc; m, c = Y
    return any(ycls(fmul(m, x) ^ c) == ycls(cc) for cc in [c] ) if False else ycls(yc ^ fmul(m, x)) == c
# (a point (x, yc+w) lies on y = m x + c + w' for suitable w'; class condition: yc - m x in c + W)
# shared line classes geometrically
all_lcls = sorted({(m, ycls(c)) for m in F for c in F})
assert len(all_lcls) == 64
def shared(X1, X2): return sum(1 for Y in all_lcls if incident(X1, Y) and incident(X2, Y))
# long orbit
m0 = 1
assert m0 not in {fmul(theta, b) for b in F4}
R0cls = sorted({(m0, ycls(c)) for c in F})
assert len(R0cls) == 4
def beta(i, m):
    return (m, ycls(X[i][1] ^ fmul(m, X[i][0])))
rows = []
Ya = [(0, ycls(c)) for c in F]; Ya = sorted(set(Ya))
fixed = (0, ycls(0))
assert lcls_img(rho, fixed) == fixed
Ya0 = min(y for y in Ya if y != fixed)
orbA0 = [Ya0, lcls_img(rho, Ya0), lcls_img(kmul(rho, rho), Ya0)]
assert len(set(orbA0)) == 3
for i in range(4):
    L = []
    for gi in range(12):
        k = idxk[gi]
        m = slope_img(k, m0)
        Z = beta(i, m)
        Zb = lcls_img(kinv(k), Z)
        L.append(R0cls.index(Zb))
    S = []
    for c in range(4):
        k = reps[c]
        m = slope_img(k, 0)
        Z = beta(i, m)
        Zb = lcls_img(kinv(k), Z)
        if Zb == fixed: S.append(12)
        else:
            e = orbA0.index(Zb)
            S.append(kidx[kmul(k, P[e])])
    rows.append(L + S)
# label E_u (own implementation)
def lab_act(u, v):  # u . label
    return v if v >= 12 else kidx[kmul(idxk[u], idxk[v])]
def E(u, a, b):
    ku = idxk[u]; kui = kinv(ku)
    c = 0
    for gi in range(12):
        if a[gi] == b[kidx[kmul(kui, idxk[gi])]]: c += 1
    for cc in range(4):
        c2 = cos[kmul(kui, reps[cc])]
        va = a[12 + cc]; vb = b[12 + c2]
        if va < 12:
            if vb < 12 and lab_act(u, vb) == va: c += 1
        elif va == vb: c += 1
    return c
bad = 0
for u in range(12):
    for i in range(4):
        for j in range(4):
            geo = shared(X[i], pcls_img(idxk[u], X[j]))
            lb = E(u, rows[i], rows[j])
            want = 0 if (u == 0 and i != j) else (4 if u != 0 else 16)
            if u == 0 and i == j: want = 16
            if geo != lb or geo != want: bad += 1
print("geometric shared counts == label E_u == model value for all u,i,j:", bad == 0)
with open("pg16_array.txt", "w") as f:
    f.write("# PG(2,16), H=(Z4xZ4):Z3, rows = levels (rk48 labels)\n")
    for r in rows: f.write(" ".join(map(str, r)) + "\n")
print("\n".join(" ".join(map(str, r)) for r in rows))
