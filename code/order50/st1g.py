# st1g.py ALPHA -- stage 1 (supports in Z5) for the special rows of GM(k), a_k = ALPHA.
# A row pair a is given by the 8 masks of row (a,1): special column pairs (S, S^c), nonspecial pairs (A, B), |A|+|B| = 5.
# self: sum_j autocorr(c_j) = 20*[0] + 10*(d != 0);  cross (a != a''): sum_j cross(c_j, c''_j) = 10 for all d.
import itertools, sys
import numpy as np
al = int(sys.argv[1]); ns = 4 - al
pc = [bin(m).count("1") for m in range(32)]
def cross(m1, m2): return [sum(1 for a in range(5) if m1 >> a & 1 and m2 >> ((a + d) % 5) & 1) for d in range(5)]
X = np.array([[cross(a, b) for b in range(32)] for a in range(32)])
def shift(m, t): return ((m << t) | (m >> (5 - t))) & 31
def mulm(m, k): return sum(1 << (i * k % 5) for i in range(5) if m >> i & 1)
sp = [(S, 31 ^ S) for S in range(1, 31)]
nsp = [(A, B) for A in range(1, 31) for B in range(1, 31) if pc[A] + pc[B] == 5]
pairs_self = lambda pr: X[pr[0], pr[0]] + X[pr[1], pr[1]]
# enumerate rows by combining pair contributions
def gen():
    lists = [sp] * al + [nsp] * ns
    out = []
    def rec(i, cur, acc):
        if i == 4:
            if (acc == np.array([20, 10, 10, 10, 10])).all(): out.append(tuple(cur))
            return
        for pr in lists[i]:
            a2 = acc + pairs_self(pr)
            if (a2[1:] > 10).any(): continue
            rec(i + 1, cur + list(pr), a2)
    rec(0, [], np.zeros(5, dtype=int))
    return out
rows = gen()
print("alpha", al, "rows", len(rows), flush=True)
R = np.array(rows)
def colcanon(r):
    """canonical form of a row under column operations, Aut(Z5), row complement"""
    best = None
    for k in (1, 2, 3, 4):
        for comp in (0, 1):
            c = [mulm(m, k) ^ (31 * comp) for m in r]
            parts = []
            sps = []
            for i in range(al):
                S = c[2 * i]
                sps.append(min(min(shift(S, t), shift(31 ^ S, t)) for t in range(5)))
            sps.sort()
            nss = []
            for i in range(al, 4):
                A, B = c[2 * i], c[2 * i + 1]
                a = min(shift(A, t) for t in range(5)); b = min(shift(B, t) for t in range(5))
                nss.append(min((a, b), (b, a)))
            nss.sort()
            key = (tuple(sps), tuple(nss))
            if best is None or key < best: best = key
    return best
def expand(key):
    sps, nss = key
    r = []
    for S in sps: r += [S, 31 ^ S]
    for (a, b) in nss: r += [a, b]
    return tuple(r)
R1 = sorted(set(colcanon(r) for r in rows))
R1 = [expand(k) for k in R1]
for r in R1: assert r in set(rows)
print("row-1 normal forms", len(R1), flush=True)
def rownorm(r):
    best = None
    for t in range(5):
        x = tuple(shift(m, t) for m in r)
        for y in (x, tuple(31 ^ m for m in x)):
            if best is None or y < best: best = y
    return best
tot = 0
with open("st1g_a%d.txt" % al, "w") as f:
    for r1 in R1:
        v = sum(X[r1[j], R[:, j]] for j in range(8))
        O = sorted(set(rownorm(tuple(r)) for r in R[(v == 10).all(axis=1)]))
        O = np.array(O) if O else np.zeros((0, 8), dtype=int)
        n = len(O)
        if al == 1: sols = [()]
        elif al == 2: sols = [(i,) for i in range(n)]
        else:
            adj = np.zeros((n, n), dtype=bool)
            for i in range(n):
                vv = sum(X[O[i, j], O[:, j]] for j in range(8))
                adj[i] = (vv == 10).all(axis=1)
            if al == 3: sols = [(i, j) for i in range(n) for j in range(i + 1, n) if adj[i, j]]
            else: sols = [(i, j, k) for i in range(n) for j in range(i + 1, n) if adj[i, j] for k in range(j + 1, n) if adj[i, k] and adj[j, k]]
        print("r1", r1, "orthogonal rows (mod shift, complement)", n, "structures", len(sols), flush=True)
        tot += len(sols)
        for s in sols:
            f.write(" ".join(map(str, r1)) + " " + " ".join(" ".join(map(str, O[i])) for i in s) + "\n")
print("TOTAL structures", tot)
