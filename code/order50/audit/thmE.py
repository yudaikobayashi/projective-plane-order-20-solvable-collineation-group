# thmE.py (audit_order50) -- own implementation of the computation of Theorem E, from the model of notes/order50.md par. 2
# (re-derived by hand).  Hbar = Z10 = Z5 x <zbar>; 8 point-class orbits (a,eps), 8 line-class orbits (a',beta);
# T_ij subset of Hbar;  (i),(ii): the supports in Z5 of the cells are S_aa' for eps = beta and its complement otherwise;
# (iii): with f_ij(s) = +1/-1 (the zbar-coordinate of the element of T_ij over s in the support),
#   C_ii'(d) = sum_j sum_s f_ij(s) f_i'j(s+d) = 0 for all d in Z5, except C_ii(0) = 20;
#   the support part of (iii) is: the 4x4 array u = 2S - 1 has rows orthogonal under summed cyclic correlation.
# Gauge used (never more than is available): columns: first sign of each cell of row (1,1) is +; rows != (1,1): first sign +.
import itertools, sys, time
import numpy as np
t0 = time.time()
def cyc(m, t): return ((m << t) | (m >> (5 - t))) & 31
def corr(m1, m2):
    a = [1 if m1 >> i & 1 else -1 for i in range(5)]; b = [1 if m2 >> i & 1 else -1 for i in range(5)]
    return [sum(a[i] * b[(i + d) % 5] for i in range(5)) for d in range(5)]
C = [[corr(a, b) for b in range(32)] for a in range(32)]
rows = [r for r in itertools.product(range(32), repeat=4) if [sum(C[m][m][d] for m in r) for d in range(5)] == [20, 0, 0, 0, 0]]
orth = lambda r, s: all(sum(C[a][b][d] for a, b in zip(r, s)) == 0 for d in range(5))
def norm(r): return min(tuple(cyc(m, t) ^ x for m in r) for t in range(5) for x in (0, 31))
r1 = (1, 1, 3, 5)
# every row is equivalent to r1 under column permutations, column translations and column complements, up to Aut(Z5)?  count the orbit
orb = set()
for p in itertools.permutations(range(4)):
    for ts in itertools.product(range(5), repeat=4):
        for xs in itertools.product((0, 31), repeat=4):
            orb.add(tuple(cyc(r1[p[k]], ts[k]) ^ xs[k] for k in range(4)))
print("rows", len(rows), "; orbit of (1,1,3,5) under column operations:", len(orb), "; equal sets:", orb == set(rows))
cand = sorted(set(norm(r) for r in rows if orth(r1, r)))
arrays = [(r1, a, b, c) for a, b, c in itertools.combinations(cand, 3) if orth(a, b) and orth(a, c) and orth(b, c)]
print("rows orthogonal to row 1 (mod translation, complement):", len(cand), "; four-row support arrays:", len(arrays)); sys.stdout.flush()

def stage2(M):
    # positions of row i = (a, eps): list of (column j, s);  column j = (a', beta)
    pos = []
    for a in range(4):
        for eps in range(2):
            P = []
            for ap in range(4):
                for beta in range(2):
                    m = M[a][ap] if eps == beta else 31 ^ M[a][ap]
                    P += [(2 * ap + beta, s) for s in range(5) if m >> s & 1]
            assert len(P) == 20
            pos.append(P)
    def mats(i, k):  # Md[d][p][q] = 1 if same column and s_q - s_p = d
        Md = np.zeros((5, 20, 20), dtype=np.int32)
        for p, (j, s) in enumerate(pos[i]):
            for q, (j2, s2) in enumerate(pos[k]):
                if j == j2: Md[(s2 - s) % 5, p, q] = 1
        return Md
    cands = []
    for i in range(8):
        P = pos[i]
        fixed = [p for p in range(20) if p == 0 or (i == 0 and P[p][0] != P[p - 1][0])]
        free = [p for p in range(20) if p not in fixed]
        n = len(free)
        X = np.ones((1 << n, 20), dtype=np.int8)
        idx = np.arange(1 << n, dtype=np.int64)
        for b, p in enumerate(free): X[:, p] = 1 - 2 * ((idx >> b) & 1)
        Md = mats(i, i); ok = np.ones(1 << n, dtype=bool)
        for d in (1, 2):
            v = np.zeros(1 << n, dtype=np.int32)
            for p, q in zip(*np.nonzero(Md[d])): v += X[:, p].astype(np.int32) * X[:, q]
            ok &= v == 0
        cands.append(X[ok])
    nodes = [0] * 9; best = [0]
    M2 = {(i, k): mats(i, k) for i in range(8) for k in range(8) if i < k}
    def dfs(d, cur):
        nodes[d] += 1
        if d == 8: return
        for x in cur[d]:
            new = list(cur); dead = False
            for k in range(d + 1, 8):
                A = np.einsum('p,dpq->dq', x.astype(np.int32), M2[(d, k)])       # 5 x 20
                keep = ~(new[k].astype(np.int32) @ A.T).any(axis=1)
                new[k] = new[k][keep]
            dfs(d + 1, new)
    # plain version: no early termination on empty candidate lists (a row with no candidates just has no children)
    dfs(0, cands)
    return [len(c) for c in cands], nodes
tot = 0
FIRST = int(sys.argv[1]) if len(sys.argv) > 1 else 0
for n, M in enumerate(arrays):
    if n < FIRST: continue
    nc, nodes = stage2(M)
    tot += nodes[8]
    print("array", n, [list(r) for r in M[1:]], "row candidates", nc, "nodes by depth", nodes, "complete arrays", nodes[8], "%.0fs" % (time.time() - t0)); sys.stdout.flush()
print("TOTAL complete arrays", tot)
