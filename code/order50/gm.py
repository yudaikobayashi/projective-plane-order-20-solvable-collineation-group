# gm.py -- special rows of the model GM(k) (quotient by a subgroup U_k of order 5 with a_k = alpha >= 1), n = 20.
# Same equations as elq.py for the special rows (those on the lines through c fixed by U_k), but only the
# 2*alpha special column pairs have the pairing (S, S^c); the other columns carry sets with |A|+|B| = 5.
# Usage: python gm.py ALPHA [first last]      reads st1g_a<ALPHA>.txt, writes gm_a<ALPHA>.log (one line per structure)
import numpy as np, sys, time, os
from elq import Grp, cyc, check_even, check_full, Stage2

class Stage2F(Stage2):
    """Stage2 with a fast generation of the self-valid sign vectors (meet in the middle over the columns)."""
    def __init__(s, G, supp, sameline, n, u, order=None):
        s.G = G; s.R = len(supp); s.C = len(supp[0]); s.n = n; s.u = u
        s.order = order or list(range(s.R)); s.supp = supp; s.sameline = sameline
        s.E = [[(j, p) for j in range(s.C) for p in sorted(supp[i][j])] for i in range(s.R)]
        s.L = [len(e) for e in s.E]
        nq = len(G.cos); s.qi = {q: t for t, q in enumerate(G.cos)}
        s.Cm = {}
        for i in range(s.R):
            for k in range(s.R):
                M = np.zeros((nq, s.L[i], s.L[k]), dtype=np.int32)
                for a, (j, p) in enumerate(s.E[i]):
                    for b, (j2, q) in enumerate(s.E[k]):
                        if j == j2:
                            h = G.mul[G.inv[p]][q]
                            M[s.qi[G.rep[h]], a, b] = G.sgn[h]
                s.Cm[i, k] = M
        par = list(range(s.R + s.C))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        s.fixed = [[] for _ in range(s.R)]
        for i in s.order:
            for a, (j, p) in enumerate(s.E[i]):
                if a > 0 and s.E[i][a - 1][0] == j: continue
                ri, cj = find(i), find(s.R + j)
                if ri != cj:
                    par[ri] = cj; s.fixed[i].append(a)
        s.cand = [s.fastcand(i) for i in range(s.R)]
        s.nodes = [0] * (s.R + 1); s.sols = []; s.maxdepth = 0

    def fastcand(s, i):
        G = s.G; L = s.L[i]
        qs = [s.qi[q] for q in G.cos if q != G.rep[G.e]]
        # per column: all sign assignments and their contributions
        cols = {}
        for a, (j, p) in enumerate(s.E[i]): cols.setdefault(j, []).append(a)
        parts = []
        for j in sorted(cols):
            idx = cols[j]
            free = [a for a in idx if a not in s.fixed[i]]
            n = 1 << len(free)
            X = np.ones((n, len(idx)), dtype=np.int32)
            ar = np.arange(n)
            for t, a in enumerate(free): X[:, idx.index(a)] = 1 - 2 * ((ar >> t) & 1)
            c = np.stack([np.einsum('ra,ab,rb->r', X, s.Cm[i, i][q][np.ix_(idx, idx)], X) for q in qs], axis=1)
            parts.append((idx, X, c))
        def combine(ps):
            idx = []; X = np.zeros((1, 0), dtype=np.int32); c = np.zeros((1, len(qs)), dtype=np.int64)
            for (i2, X2, c2) in ps:
                n1, n2 = len(X), len(X2)
                X = np.concatenate([np.repeat(X, n2, axis=0), np.tile(X2, (n1, 1))], axis=1)
                c = np.repeat(c, n2, axis=0) + np.tile(c2, (n1, 1))
                idx = idx + i2
            return idx, X, c
        h = len(parts) // 2
        i1, X1, c1 = combine(parts[:h]); i2, X2, c2 = combine(parts[h:])
        B = 1000
        key = lambda c: ((c + 200) * (B ** np.arange(len(qs)))).sum(axis=1)
        k1 = key(c1); k2 = key(-c2)
        o2 = np.argsort(k2, kind='stable'); k2s = k2[o2]
        lo = np.searchsorted(k2s, k1, 'left'); hi = np.searchsorted(k2s, k1, 'right')
        cnt = hi - lo
        tot = int(cnt.sum())
        out = np.zeros((tot, L), dtype=np.int8)
        left = np.repeat(np.arange(len(k1)), cnt)
        offs = np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)
        right = o2[np.repeat(lo, cnt) + offs]
        out[:, i1] = X1[left]; out[:, i2] = X2[right]
        return out

def build(masks, al):
    """masks: al rows of 8 masks (row (a,1)); returns G and the 2*al x 8 supports (coset representatives 0..4 of Z10)."""
    G, els = cyc((10,), (5,))
    supp = []
    for a in range(al):
        r = masks[a]
        supp.append([{q for q in range(5) if m >> q & 1} for m in r])
        supp.append([{q for q in range(5) if not (m >> q & 1)} for m in r])
    return G, supp

if __name__ == "__main__":
    al = int(sys.argv[1])
    lines = open("st1g_a%d.txt" % al).read().split("\n")
    lines = [l for l in lines if l.strip()]
    first = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    last = int(sys.argv[3]) if len(sys.argv) > 3 else len(lines)
    logn = "gm_a%d.log" % al
    done = set()
    if os.path.exists(logn):
        for l in open(logn):
            if l.startswith("S "): done.add(int(l.split()[1]))
    t0 = time.time()
    same = lambda i, k: i // 2 == k // 2
    order = [2 * a for a in range(al)] + [2 * a + 1 for a in range(al)]
    for n in range(first, last):
        if n in done: continue
        v = list(map(int, lines[n].split()))
        masks = [v[8 * a:8 * a + 8] for a in range(al)]
        G, supp = build(masks, al)
        assert check_even(G, supp, same, 20, 5)
        S = Stage2F(G, supp, same, 20, 5, order=order)
        ns = S.run(maxsols=100000)
        with open(logn, "a") as f:
            f.write("S %d nodes %s sols %d cand %s t %.0f\n" % (n, S.nodes, ns, [len(c) for c in S.cand], time.time() - t0))
            for sol in S.sols:
                if sol is None: continue
                T = S.lift(sol); assert check_full(G, T, same, 20, 5)
                f.write("SOL %d %s\n" % (n, ";".join(",".join("".join(map(str, sorted(c))) or "-" for c in r) for r in T)))
