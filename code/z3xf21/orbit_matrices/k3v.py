"""Independent re-implementation of the K3-level test (s81_verify, 2026-12-15).
Written from the math only (not from k3x5.c):
  X[(i,t),(j,u)] = x[i][j][(u-t) mod 3],  x[i][j][d] = c0 + c1 w + c2 w^2,  c >= 0,  c0+c1+c2 = b[i][j][d].
  Rows (i,t),(i',t') of X:  sum_j sum_u x[i][j][u-t] conj x[i'][j][u-t'] = C_delta(i,i'),  delta = t - t'... (see below)
  We use the x-domain correlations C_delta(i,i') = sum_j sum_d x[i][j][d] * conj(x[i'][j][d+delta])  (delta = 0,1,2)
  and require C_delta(i,i') = T_delta(i,i').  For X X* = n I:  T_0(i,i) = n, all others 0.
  (equivalently U_s U_s* = n I for s = 0,1,2 with U_s = sum_d x_d w^{sd};  D_s = sum_delta w^{-s delta} C_delta.)
Eisenstein integers z = a + b w stored as (a, b).
Gauge (only things re-derived by hand):
  * column phase: x[.][j][.] -> w^k x[.][j][.]  keeps every C_delta.  Used on ONE row g (each cell of g canonical).
  * if every target is n I: x_d -> w^d x_d (C_delta -> w^{-delta} C_delta) and x -> conj x keep the targets; g is reduced
    to the minimum of its 6 images (after re-canonicalising cells).
  * no row gauge, no other pruning than: cell / partial norm <= n, column norm (sum_i over rows of a cell norm) is NOT used.
usage: python -I k3v.py infile [start stop] [--maxsol k]   -> one line per instance on stdout
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import sys, os, time, itertools
import numpy as np

def enorm(a, b): return a * a - a * b + b * b
def mulw(z):  # (a + b w) w = -b + (a - b) w
    a, b = z[..., 0], z[..., 1]
    return np.stack([-b, a - b], -1)
def econj(z):  # conj(a + b w) = a + b w^2 = (a - b) - b w
    a, b = z[..., 0], z[..., 1]
    return np.stack([a - b, -b], -1)
def cprod(z, w):  # z * conj(w), elementwise
    a, b = z[..., 0], z[..., 1]; c, d = w[..., 0], w[..., 1]
    return np.stack([a * (c - d) + b * d, b * c - a * d], -1)

def cell_options(bt):
    """all (3,2) arrays x with x_d = split of bt[d] into 3 nonneg parts"""
    per = []
    for m in bt:
        per.append([(c0 - c2, c1 - c2) for c0 in range(m + 1) for c1 in range(m + 1 - c0) for c2 in [m - c0 - c1]])
    out = np.array([list(p) for p in itertools.product(*per)], dtype=np.int64).reshape(-1, 3, 2)
    return out

def canon_cell(x):
    """x: (k,3,2) -> canonical representative among x, w x, w^2 x (lexicographic on the 6 ints)"""
    r = [x, mulw(x), mulw(mulw(x))]
    flat = [y.reshape(len(x), 6) for y in r]
    best = flat[0].copy()
    for f in flat[1:]:
        # lexicographic min row-wise
        less = np.zeros(len(x), bool); eq = np.ones(len(x), bool)
        for t in range(6):
            less |= eq & (f[:, t] < best[:, t]); eq &= f[:, t] == best[:, t]
        best[less] = f[less]
    return best.reshape(-1, 3, 2)

def cell_feats(x):
    """norm sum_d |x_d|^2 and self correlation s1 = sum_d x_d conj x_{d+1}"""
    nm = enorm(x[..., 0], x[..., 1]).sum(-1)
    s1 = cprod(x, np.roll(x, -1, axis=-2)).sum(-2)
    return nm, s1

def enum_half(opts, cols, nmax):
    """all combos over columns cols with partial norm <= nmax -> coords (n, len(cols), 3, 2), norm (n,), s1 (n,2)"""
    co = np.zeros((1, 0, 3, 2), np.int64); nm = np.zeros(1, np.int64); s1 = np.zeros((1, 2), np.int64)
    for j in cols:
        o = opts[j]; onm, os1 = cell_feats(o)
        k = len(o); n = len(co)
        nm2 = (nm[:, None] + onm[None, :]).reshape(-1)
        keep = nm2 <= nmax
        ii = np.repeat(np.arange(n), k)[keep]; kk = np.tile(np.arange(k), n)[keep]
        co = np.concatenate([co[ii], o[kk][:, None]], 1); nm = nm2[keep]; s1 = s1[ii] + os1[kk]
    return co, nm, s1

OFF, BASE = 64, 128
def encode(nm, comps):
    """nm (n,), comps (n,m) ints in [-64,63] -> int64 key; returns key and validity mask"""
    ok = (nm >= 0) & (nm < 32) & np.all((comps >= -OFF) & (comps < BASE - OFF), 1)
    key = nm.astype(np.int64).copy()
    for t in range(comps.shape[1]): key = key * BASE + (comps[:, t] + OFF)
    return key, ok

def cross_matrix(v):
    """v: (N,3,2) row -> L (N*3*2, 6) with x_flat @ L = (C_0, C_1, C_2) of x against v, C_delta = sum x_d conj v_{d+delta}"""
    N = len(v); L = np.zeros((N, 3, 2, 6), np.int64)
    for j in range(N):
        for d in range(3):
            for de in range(3):
                c, dd = v[j][(d + de) % 3]
                L[j, d, 0, 2 * de] = c - dd; L[j, d, 0, 2 * de + 1] = -dd   # a * conj(w)
                L[j, d, 1, 2 * de] = dd;     L[j, d, 1, 2 * de + 1] = c     # b w * conj(w)
    return L.reshape(N * 6, 6)

class Row:
    def __init__(self, opts, nmax):
        self.N = len(opts); N = self.N
        lg = [np.log(len(o)) for o in opts]
        order = sorted(range(N), key=lambda j: -lg[j]); A, B = [], []; sa = sb = 0.0
        for j in order:   # greedy balance of log sizes
            if (sa <= sb and len(A) < (N + 1) // 2) or len(B) >= N // 2: A.append(j); sa += lg[j]
            else: B.append(j); sb += lg[j]
        self.A, self.B = sorted(A), sorted(B)
        self.hA = enum_half(opts, self.A, nmax); self.hB = enum_half(opts, self.B, nmax)

    def join(self, tgt_n, tgt_s1, vs=()):
        """rows with norm tgt_n, s1 = tgt_s1 and cross C_delta(row, v) = tgt for each (v, tgt) in vs"""
        (cA, nA, sA), (cB, nB, sB) = self.hA, self.hB
        N = self.N
        fA = [sA]; fB = [sB]
        for v, tg in vs:
            L = cross_matrix(v).reshape(N, 6, 6)
            fA.append(cA.reshape(len(cA), -1) @ L[self.A].reshape(-1, 6))
            fB.append(cB.reshape(len(cB), -1) @ L[self.B].reshape(-1, 6))
        FA = np.concatenate(fA, 1); FB = np.concatenate(fB, 1)
        tgt = np.concatenate([np.array(tgt_s1)] + [np.array(tg).reshape(-1) for v, tg in vs])
        kB, okB = encode(nB, FB)
        kA, okA = encode(tgt_n - nA, tgt[None, :] - FA)
        iB = np.nonzero(okB)[0]; order = np.argsort(kB[iB], kind="stable"); sk = kB[iB][order]
        iA = np.nonzero(okA)[0]
        lo = np.searchsorted(sk, kA[iA], "left"); hi = np.searchsorted(sk, kA[iA], "right")
        cnt = hi - lo; tot = int(cnt.sum())
        if tot == 0: return np.zeros((0, N, 3, 2), np.int64)
        ia = np.repeat(iA, cnt); off = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        ib = iB[order[np.repeat(lo, cnt) + off]]
        out = np.zeros((tot, N, 3, 2), np.int64)
        out[:, self.A] = cA[ia]; out[:, self.B] = cB[ib]
        return out

def is_min6(V):
    """V (n,N,3,2) with canonical cells -> mask: V is lexicographically <= canon(g V) for the 6 global maps"""
    n, N = V.shape[0], V.shape[1]
    flatV = V.reshape(n, -1)
    keep = np.ones(n, bool)
    dpow = [0, 1, 2]
    for cj in (0, 1):
        for sh in range(3):
            if cj == 0 and sh == 0: continue
            W = econj(V) if cj else V.copy()
            for d in range(3):   # x_d -> w^{sh*d} x_d
                for _ in range((sh * d) % 3): W[:, :, d] = mulw(W[:, :, d])
            W = canon_cell(W.reshape(-1, 3, 2)).reshape(n, N, 3, 2)
            fW = W.reshape(n, -1)
            less = np.zeros(n, bool); eq = np.ones(n, bool)
            for t in range(fW.shape[1]):
                less |= eq & (fW[:, t] < flatV[:, t]); eq &= fW[:, t] == flatV[:, t]
            keep &= ~less
    return keep

def full_check(x, T):
    """x (N,N,3,2) ints, T[delta][i][i'] Eisenstein -> rebuild X (3N x 3N complex) and test X X* against targets"""
    N = len(x); w = np.exp(2j * np.pi / 3)
    xc = x[..., 0] + x[..., 1] * w
    X = np.zeros((3 * N, 3 * N), complex)
    for i in range(N):
        for t in range(3):
            for j in range(N):
                for u in range(3): X[3 * i + t, 3 * j + u] = xc[i, j, (u - t) % 3]
    G = X @ X.conj().T
    Tc = np.zeros((3 * N, 3 * N), complex)
    for i in range(N):
        for t in range(3):
            for i2 in range(N):
                for t2 in range(3):
                    de = (t - t2) % 3   # row (i,t).(i2,t2) = sum_j sum_d x[i][j][d] conj x[i2][j][d + t - t2]
                    Tc[3 * i + t, 3 * i2 + t2] = T[de][i][i2][0] + T[de][i][i2][1] * w
    return np.abs(G - Tc).max() < 1e-6

def targets_from_D(N, NT, D=None):
    """T[delta][i][i'] (Eisenstein ints).  D=None: n I.  Else D[s][i][i'] = (re, im) in the k3x5 file convention
    (value re + im w of sum_j U_s[i][j] conj U_s[i'][j]); C_delta = (1/3) sum_s w^{s delta} D_s."""
    T = np.zeros((3, N, N, 2), np.int64)
    if D is None:
        for i in range(N): T[0, i, i, 0] = NT
        return T
    for de in range(3):
        for i in range(N):
            for i2 in range(N):
                acc = np.zeros(2, np.int64)
                for s in range(3):
                    z = np.array(D[s][i][i2], np.int64)
                    for _ in range((s * de) % 3): z = mulw(z)
                    acc += z
                assert acc[0] % 3 == 0 and acc[1] % 3 == 0, "D not consistent"
                T[de, i, i2] = acc // 3
    return T

def solve(b, NT, D=None, maxsol=1, log=None):
    N = len(b)
    T = targets_from_D(N, NT, D)
    diag = D is None
    opts = [[None] * N for _ in range(N)]
    for i in range(N):
        for j in range(N):
            o = cell_options(b[i][j])
            nm, _ = cell_feats(o)
            opts[i][j] = o[nm <= T[0, i, i, 0]]
    nmax = [int(T[0, i, i, 0]) for i in range(N)]
    # canonical (column-gauged) rows of every row: count, choose the smallest as gauge row g
    can = []
    for i in range(N):
        co = []
        for j in range(N):
            o = opts[i][j]; c = canon_cell(o)
            co.append(o[np.all(c.reshape(len(o), 6) == o.reshape(len(o), 6), 1)])
        R = Row(co, nmax[i]).join(nmax[i], T[1, i, i])
        can.append(R)
    counts = [len(R) for R in can]
    g = int(np.argmin(counts))
    V = can[g]
    if diag and len(V): V = V[is_min6(V)]
    info = dict(counts=counts, g=g, n0=len(V))
    if log: log(f"  canonical rows per row {counts}, gauge row {g}, first rows after 6-fold reduction {len(V)}")
    if len(V) == 0: return "contradiction", None, info
    others = [i for i in range(N) if i != g]
    rows = {i: Row(opts[i], nmax[i]) for i in others}
    if log: log("  half sizes " + str({i: (len(rows[i].hA[0]), len(rows[i].hB[0])) for i in others}))
    kills = {i: 0 for i in others}
    nsol = 0; sol = None; nodes = 0
    t0 = time.time()
    for iv, v in enumerate(V):
        nodes += 1
        if log and iv % 100 == 0: log(f"  first row {iv}/{len(V)} kills {kills} {time.time() - t0:.0f}s")
        lists = {}; dead = False
        for i in sorted(others, key=lambda i: -kills[i]):
            L = rows[i].join(nmax[i], T[1, i, i], [(v, T[:, i, g])])
            if len(L) == 0: kills[i] += 1; dead = True; break
            lists[i] = L
        if dead: continue
        chosen = {g: v}
        def dfs(lists):
            nonlocal nsol, sol, nodes
            nodes += 1
            if not lists:
                nsol += 1
                if sol is None:
                    sol = np.stack([chosen[i] for i in range(N)])
                return nsol >= maxsol
            i = min(lists, key=lambda k: len(lists[k]))
            rest = [k for k in lists if k != i]
            for w in lists[i]:
                new = {}; ok = True
                for k in rest:
                    L = lists[k]; M = cross_matrix(w)
                    C = L.reshape(len(L), -1) @ M
                    keep = np.all(C == T[:, k, i].reshape(-1)[None, :], 1)
                    if not keep.any(): ok = False; break
                    new[k] = L[keep]
                if not ok: continue
                chosen[i] = w
                if dfs(new): return True
                del chosen[i]
            return False
        if dfs(lists): break
    info.update(nodes=nodes, nsol=nsol, kills=[kills.get(i, 0) for i in range(N)])
    if nsol:
        info["check"] = full_check(sol, T)
        return "found", sol, info
    return "contradiction", None, info

def parse(line):
    name, rest = line.split("|", 1)
    parts = rest.split("|")
    rows = [list(map(int, r.split())) for r in parts[0].split("/")]
    N = len(rows)
    b = [[tuple(rows[i][3 * j + d] for d in range(3)) for j in range(N)] for i in range(N)]
    D = None
    if len(parts) > 1 and parts[1].strip():
        v = list(map(int, parts[1].split())); k = 0
        D = [[[None] * N for _ in range(N)] for _ in range(3)]
        for s in range(3):
            for i in range(N):
                for i2 in range(N): D[s][i][i2] = (v[k], v[k + 1]); k += 2
    return name.strip(), b, D

if __name__ == "__main__":
    import idlev
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    maxsol = 1
    for a in sys.argv[1:]:
        if a.startswith("--maxsol="): maxsol = int(a.split("=")[1])
    NT = 26
    for a in sys.argv[1:]:
        if a.startswith("--n="): NT = int(a.split("=")[1])
    lines = [l for l in open(args[0]) if "|" in l]
    start = int(args[1]) if len(args) > 1 else 0; stop = int(args[2]) if len(args) > 2 else len(lines)
    print(idlev.LINE, flush=True)
    for k in range(start, min(stop, len(lines))):
        name, b, D = parse(lines[k])
        t0 = time.time()
        res, sol, info = solve(b, NT, D, maxsol, log=lambda m: print(m, flush=True))
        print(f"{k} {name}: {res} {info} {time.time() - t0:.1f}s", flush=True)
