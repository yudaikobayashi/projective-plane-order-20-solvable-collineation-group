# elq2.py -- independent second implementation for n = 20 (written separately from elq.py).
# Ring R = Z[Z10]/(z+1) = Z[x]/(x^5-1) for the signs, sets in Z5 for the supports.
# Rows (a,b), a=0..3, b=0,1; columns (a',b').  Cell ((a,b),(a',b')): support S[a][a'] if b==b' else complement.
# F F* = 20 I  (F: 8x8 over R, entries with coefficients 0,+1,-1 on the supports).
# Plain depth-first search in the row order (1,1),(2,1),(3,1),(4,1),(1,2),... without forward checking;
# gauge: LAST entry of each cell of row 0 is +, LAST entry of every other row is +.
import itertools, sys, time
import numpy as np
Z5 = range(5)
def subsets(): return [frozenset(s) for k in range(6) for s in itertools.combinations(Z5, k)]
def diffs(A, B):   # number of (a,b), b-a = d
    c = [0]*5
    for a in A:
        for b in B: c[(b-a) % 5] += 1
    return c
ALL = frozenset(Z5)
# ---- stage 1 (independent): a row = 4 sets; cells S, S^c ; self: sum over 8 cells of diffs = [20,10,10,10,10]
SS = [s for s in subsets() if 0 < len(s) < 5]
def rowdiff(r1, r2):
    c = [0]*5
    for A, B in zip(r1, r2):
        for X, Y in ((A, B), (ALL-A, ALL-B)):
            d = diffs(X, Y)
            for i in Z5: c[i] += d[i]
    return c
rows = [r for r in itertools.product(SS, repeat=4) if rowdiff(r, r) == [20, 10, 10, 10, 10]]
r1 = (frozenset({0}), frozenset({0}), frozenset({0, 1}), frozenset({0, 2}))
assert r1 in rows
o1 = [r for r in rows if rowdiff(r1, r) == [10]*5]
print("rows", len(rows), "orthogonal to r1", len(o1), flush=True)
# ordered triples of mutually orthogonal rows among o1
idx = {r: i for i, r in enumerate(o1)}
adj = [[rowdiff(a, b) == [10]*5 for b in o1] for a in o1]
trip = 0; arrays = set()
def norm(r):   # translation / complement class of a row
    best = None
    for t in Z5:
        x = tuple(frozenset((e+t) % 5 for e in s) for s in r)
        for y in (x, tuple(ALL-s for s in x)):
            key = tuple(tuple(sorted(s)) for s in y)
            if best is None or key < best: best = key
    return best
for i in range(len(o1)):
    for j in range(len(o1)):
        if not adj[i][j]: continue
        for k in range(len(o1)):
            if adj[i][k] and adj[j][k]:
                trip += 1
                arrays.add(frozenset((norm(o1[i]), norm(o1[j]), norm(o1[k]))))
print("ordered triples", trip, "arrays up to row translation/complement/order", len(arrays), flush=True)
arrays = sorted(tuple(sorted(a)) for a in arrays)

# ---- stage 2
def run(structure, tag):
    S = [list(r1)] + [[frozenset(s) for s in r] for r in structure]
    cells = [[None]*8 for _ in range(8)]
    for a in range(4):
        for b in range(2):
            for a2 in range(4):
                for b2 in range(2):
                    cells[2*a+b][2*a2+b2] = sorted(S[a][a2] if b == b2 else ALL - S[a][a2])
    def cands(i):
        pos = [(j, p) for j in range(8) for p in cells[i][j]]
        if i == 0: fixed = {(j, cells[i][j][-1]) for j in range(8)}
        else: fixed = {pos[-1]}
        free = [t for t, x in enumerate(pos) if x not in fixed]
        n = 1 << len(free)
        X = np.zeros((n, 8, 5), dtype=np.int16)
        ar = np.arange(n)
        for (j, p) in fixed: X[:, j, p] = 1
        for t, f in enumerate(free):
            j, p = pos[f]; X[:, j, p] = 1 - 2*((ar >> t) & 1)
        ok = np.ones(n, dtype=bool)
        for d in (1, 2):
            v = np.zeros(n, dtype=np.int32)
            for j in range(8):
                for p in Z5: v += X[:, j, p].astype(np.int32) * X[:, j, (p+d) % 5]
            ok &= (v == 0)
        return X[ok]
    C = [cands(i) for i in range(8)]
    ORDER = [0, 2, 4, 6, 1, 3, 5, 7]
    nodes = [0]*9; sols = []
    def compatible(y, X):
        ok = np.ones(len(X), dtype=bool)
        for d in Z5:
            v = np.zeros(len(X), dtype=np.int32)
            for j in range(8):
                for p in Z5:
                    if y[j, p]: v += int(y[j, p]) * X[:, j, (p+d) % 5]
            ok &= (v == 0)
        return ok
    def dfs(d, chosen):
        nodes[d] += 1
        if d == 8: sols.append([c.copy() for c in chosen]); return
        X = C[ORDER[d]]
        for y in chosen:
            if len(X) == 0: break
            X = X[compatible(y, X)]
        for x in X:
            chosen.append(x); dfs(d+1, chosen); chosen.pop()
    dfs(0, [])
    print(tag, "self-valid", [len(c) for c in C], "nodes by depth", nodes, "max rows", max(d for d in range(9) if nodes[d]), "solutions", len(sols), flush=True)
    return nodes, len(sols)
if __name__ == "__main__":
    t0 = time.time(); tot = 0
    for n, st in enumerate(arrays):
        nd, ns = run(st, "structure %d %s" % (n, [[sum(1 << e for e in s) for s in r] for r in st]))
        tot += ns
    print("TOTAL solutions", tot, "time %.0f" % (time.time()-t0))
