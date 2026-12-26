# Audit re-implementation of the transversal arrays of order4.md §5 (order 80, a=4) and §7 (Proposition 100a).
# G: a group, Om: a central subgroup, cells = transversals of Om in G, k cells per row, n = 20, lam = 5.
#   row condition:   sum_j T_j^-1 T_j   = n + lam (G - Om)
#   cross condition: sum_j T_j^-1 T'_j  = lam G
# Symmetry used: left translation of a column (both rows), permutation of the columns. No Aut(G).
# usage: python tarr.py z4sz4 | z4xz4 | z2xz10
import sys, itertools, os
os.environ.setdefault("OMP_NUM_THREADS", "2"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "2"); os.environ.setdefault("MKL_NUM_THREADS", "2")
import numpy as np
which = sys.argv[1]
if which == 'z4xz4':
    els = [(a, b) for a in range(4) for b in range(4)]
    mulf = lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 4)
    Om = [(a, b) for a in (0, 2) for b in (0, 2)]; k = 5; need_rows = 5
elif which == 'z4sz4':   # x^a y^b, y x y^-1 = x^-1 :  (a,b)(c,d) = (a + (-1)^b c, b + d)
    els = [(a, b) for a in range(4) for b in range(4)]
    mulf = lambda x, y: ((x[0] + (y[0] if x[1] % 2 == 0 else -y[0])) % 4, (x[1] + y[1]) % 4)
    Om = [(a, b) for a in (0, 2) for b in (0, 2)]; k = 5; need_rows = 5
elif which == 'z2xz10':
    els = [(a, b) for a in range(2) for b in range(10)]
    mulf = lambda x, y: ((x[0] + y[0]) % 2, (x[1] + y[1]) % 10)
    Om = [(a, b) for a in (0, 1) for b in (0, 5)]; k = 4; need_rows = 4
n, lam = 20, 5
idx = {e: i for i, e in enumerate(els)}; g = len(els)
mul = np.array([[idx[mulf(x, y)] for y in els] for x in els])
assert all(mul[mul[a, b], c] == mul[a, mul[b, c]] for a in range(g) for b in range(g) for c in range(g))
e0 = idx[(0, 0)]; inv = [int(np.where(mul[a] == e0)[0][0]) for a in range(g)]
om = [idx[o] for o in Om]
assert all(mul[a, o] == mul[o, a] for a in range(g) for o in om), "Om not central"
assert all(mul[a, b] in om for a in om for b in om)
ninv = sum(1 for a in range(g) if a != e0 and mul[a, a] == e0)
print(which, "|G| =", g, "involutions", ninv, "abelian", bool((mul == mul.T).all()))
cos = []; seen = set()
for a in range(g):
    if a not in seen:
        c = [int(mul[a, o]) for o in om]; cos.append(c); seen |= set(c)
trans = [tuple(t) for t in itertools.product(*cos)]
N = len(trans); print("transversals", N)
def corr(A, B):            # A^-1 B
    v = np.zeros(g, dtype=np.int64)
    for a in A:
        for b in B: v[mul[inv[a], b]] += 1
    return v
auto = np.array([corr(T, T) for T in trans])
# left-translation classes of cells
tid = {frozenset(T): i for i, T in enumerate(trans)}
cls = [-1] * N; reps = []
for i, T in enumerate(trans):
    if cls[i] < 0:
        for s in range(g): cls[tid[frozenset(int(mul[s, t]) for t in T)]] = len(reps)
        reps.append(i)
print("cells up to left translation:", len(reps))
target = np.full(g, lam, dtype=np.int64); target[om] = 0; target[e0] = n
rows1 = []
def rec(start, left, acc, cur):
    if left == 0:
        if (acc == target).all(): rows1.append(tuple(cur))
        return
    for c in range(start, len(reps)):
        a2 = acc + auto[reps[c]]
        if (a2 > target).any(): continue
        cur.append(c); rec(c, left - 1, a2, cur); cur.pop()
rec(0, k, np.zeros(g, dtype=np.int64), [])
print("rows 1 (multisets of cell classes with the row condition):", len(rows1))
# number of ordered tuples of transversals with the row condition
from math import factorial
from collections import Counter
size = Counter(cls); tot = 0
for r in rows1:
    m = factorial(k)
    for c, mult in Counter(r).items(): m //= factorial(mult)
    for c in r: m *= size[c]
    tot += m
print("ordered tuples of transversals with the row condition:", tot)
if not rows1: sys.exit()
rng = np.random.default_rng(12345)
rw = rng.integers(0, 2**63, size=g, dtype=np.uint64)
tgt = np.uint64(0)
with np.errstate(over='ignore'):
    for x in range(g): tgt += rw[x] * np.uint64(lam)
transarr = np.array(trans)
def rows2(row):            # all ordered rows (tuples of transversal indices) with cross + row condition
    C = [np.array([corr(trans[reps[c]], T) for T in trans]) for c in row]      # C[j][T'] vector
    with np.errstate(over='ignore'):
        H = [(Cj.astype(np.uint64) * rw).sum(axis=1, dtype=np.uint64) for Cj in C]
        hl = (H[0][:, None] + H[1][None, :]).ravel()
        if k == 4: hr = (H[2][:, None] + H[3][None, :]).ravel()
        else: hr = (H[2][:, None, None] + H[3][None, :, None] + H[4][None, None, :]).ravel()
        order = np.argsort(hr, kind='stable'); hs = hr[order]
        needv = tgt - hl
    lo = np.searchsorted(hs, needv, 'left'); hi = np.searchsorted(hs, needv, 'right')
    out = []
    for q in np.nonzero(hi > lo)[0]:
        i0, i1 = divmod(int(q), N)
        for p in order[lo[q]:hi[q]]:
            p = int(p)
            if k == 4: rest = list(divmod(p, N))
            else: i2, r = divmod(p, N * N); rest = [i2] + list(divmod(r, N))
            tup = [i0, i1] + rest
            v = sum(C[j][tup[j]] for j in range(k))
            if (v == lam).all() and (sum(auto[t] for t in tup) == target).all(): out.append(tuple(tup))
    return out
abel = bool((mul == mul.T).all())
# ---- reduction of the rows 1 by Aut(G) (automorphisms found by brute force on generators; all of them map Om to Om here)
def automorphisms():
    gens = [idx[(1, 0)], idx[(0, 1)]]
    order = lambda x: next(m for m in range(1, g + 1) if np.linalg.matrix_power(np.eye(1), 1) is not None and pw(x, m) == e0)
    auts = []
    for a in range(g):
        for b in range(g):
            phi = {e0: e0}; fr = [e0]; ok = True
            while fr and ok:
                x = fr.pop()
                for gg, ig in zip(gens, (a, b)):
                    y = int(mul[x, gg]); iy = int(mul[phi[x], ig])
                    if y in phi:
                        if phi[y] != iy: ok = False; break
                    else: phi[y] = iy; fr.append(y)
            if ok and len(phi) == g and len(set(phi.values())) == g:
                if all(phi[int(mul[x, y])] == int(mul[phi[x], phi[y]]) for x in range(g) for y in range(g)): auts.append(phi)
    return auts
def pw(x, m):
    r = e0
    for _ in range(m): r = int(mul[r, x])
    return r
auts = automorphisms()
assert all(set(phi[o] for o in om) == set(om) for phi in auts)
print("|Aut(G)| =", len(auts))
cperm = [[cls[tid[frozenset(phi[t] for t in trans[reps[c]])]] for c in range(len(reps))] for phi in auts]
rowset = set(rows1); seenr = set(); rows1_reps = []
for r in rows1:
    if r in seenr: continue
    orb = {tuple(sorted(p[c] for c in r)) for p in cperm}
    assert orb <= rowset
    seenr |= orb; rows1_reps.append(r)
print("rows 1 up to Aut(G), column permutations and translations:", len(rows1_reps))
rows1 = rows1_reps
def compat(R1, R2):
    v = np.zeros(g, dtype=np.int64)
    for j in range(k): v += corr(trans[R1[j]], trans[R2[j]])
    return bool((v == lam).all())
counts = []; best = 1
for ri, row in enumerate(rows1):
    R = rows2(row); counts.append(len(R)); mx = 1 if not R else 2
    if len(R) >= 2:
        # characters (G abelian): compat(R,R') iff sum_j conj(That_j(chi)) That'_j(chi) = 0 for all chi != 1
        assert abel
        if which == 'z4xz4': chars = [[1j ** ((u * a + v * b) % 4) for (a, b) in els] for u in range(4) for v in range(4)]
        else: chars = [[(-1) ** (u * a) * np.exp(2j * np.pi * v * b / 10) for (a, b) in els] for u in range(2) for v in range(10)]
        chars = np.array(chars[1:])                                   # nontrivial
        ind = np.zeros((N, g)); 
        for i, T in enumerate(trans): ind[i, list(T)] = 1
        That = ind @ chars.T                                          # N x nchar
        Ra = np.array(R)                                              # m x k
        V = That[Ra]                                                  # m x k x nchar
        m = len(R); adj = {}
        # right translation R -> Rs acts on the rows compatible with row 1 and preserves compatibility of pairs
        # (cross(Rs, R's) = s^-1 cross(R, R') s), so in a set of mutually compatible rows one member may be taken
        # as the least of its 16 (or 20) translates ("rep").  Adjacency is computed from the reps to all rows.
        Rset = {r: i for i, r in enumerate(R)}
        rtr = [[tid[frozenset(int(mul[t, s_]) for t in T)] for T in trans] for s_ in range(g)]
        isrep = np.zeros(m, dtype=bool)
        for i, r in enumerate(R):
            orb = [tuple(rtr[s_][t] for t in r) for s_ in range(g)]
            assert all(o in Rset for o in orb)
            isrep[i] = (min(orb) == r)
        repidx = np.nonzero(isrep)[0]
        B = 1024
        for s in range(0, len(repidx), B):
            sel = repidx[s:s + B]
            acc = np.zeros((len(sel), m))
            for c in range(chars.shape[0]):
                Gm = np.conj(V[sel, :, c]) @ V[:, :, c].T
                acc += np.abs(Gm) ** 2
            for a_, b_ in zip(*np.nonzero(acc < 1e-6)):
                adj.setdefault(int(sel[a_]), set()).add(int(b_))
        ne = sum(len(x) for x in adj.values())      # ordered pairs (rep, any row)
        for a_ in list(adj)[:3]:
            for b_ in list(adj[a_])[:3]: assert compat(R[a_], R[b_])
        if ne: mx = 3
        cache = {}
        def cp(x, y):
            key = (x, y) if x < y else (y, x)
            if key not in cache: cache[key] = compat(R[x], R[y])
            return cache[key]
        def grow(clq, cand):            # clq: mutually compatible rows (besides row 1); returns the largest size reached, + 1 for row 1
            best_ = len(clq) + 1
            cand = sorted(cand)
            for i_, v in enumerate(cand):
                best_ = max(best_, grow(clq + [v], [w for w in cand[i_ + 1:] if cp(v, w)]))
            return best_
        if ne:
            mx = max(grow([a_], adj[a_]) for a_ in adj)
        print(f"  row1 #{ri} {row}: rows compatible with it {m} ({len(repidx)} up to right translation), compatible pairs (rep, row) {ne}, largest set of mutually compatible rows (with row 1) {mx}", flush=True)
    else:
        print(f"  row1 #{ri} {row}: rows compatible with it {len(R)}", flush=True)
    best = max(best, mx)
print("rows compatible with row 1: min", min(counts), "max", max(counts))
print("largest set of mutually compatible rows:", best, "; needed:", need_rows)
