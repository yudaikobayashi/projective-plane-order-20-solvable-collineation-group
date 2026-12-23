# elq.py -- "elation quotient" array over Hbar = H/U (U = elation subgroup of H with centre c, axis l).
# Generic stage 2: given the supports (cosets of Wbar = <z> in each cell), search the signs (lifts to Hbar).
#
# Model.  Point classes = U-orbits off l, line classes = U-orbits of lines not through c.
#   T_ij = { s in Hbar : s xbar_i  I  Lbar_j }   (i = rows = Hbar-orbits of point classes, j = columns)
#   sum_j T_ij^{-1} T_i'j = n*[i=i'] + u*(Hbar - Wbar)   if xbar_i, xbar_i' lie on the same line through c
#                         = u*Hbar                       otherwise
# Hbar is given by a multiplication table (abelian in all uses here), z = the element generating Wbar.
import numpy as np, itertools, sys, time

class Grp:
    def __init__(s, mul, z):
        s.mul = mul; s.N = len(mul); s.z = z
        s.e = [g for g in range(s.N) if all(mul[g][h] == h for h in range(s.N))][0]
        s.inv = [[h for h in range(s.N) if mul[g][h] == s.e][0] for g in range(s.N)]
        assert mul[z][z] == s.e and z != s.e
        assert all(mul[z][g] == mul[g][z] for g in range(s.N))
        s.rep = [min(g, mul[g][z]) for g in range(s.N)]          # coset representative
        s.sgn = [1 if s.rep[g] == g else -1 for g in range(s.N)]
        s.cos = sorted(set(s.rep))

def cyc(mods, z):
    els = list(itertools.product(*[range(m) for m in mods]))
    idx = {e: i for i, e in enumerate(els)}
    mul = [[idx[tuple((a + b) % m for a, b, m in zip(x, y, mods))] for y in els] for x in els]
    return Grp(mul, idx[tuple(z)]), els

def check_even(G, supp, sameline, n, u):
    """supports only: the image of the equations in Z[Hbar/Wbar]."""
    R = len(supp); C = len(supp[0])
    for i in range(R):
        for k in range(R):
            cnt = {q: 0 for q in G.cos}
            for j in range(C):
                for p in supp[i][j]:
                    for q in supp[k][j]:
                        cnt[G.rep[G.mul[G.inv[p]][q]]] += 1
            for q in G.cos:
                if sameline(i, k):
                    t = 2 * u * (0 if q == G.rep[G.e] else 1) + (n if (i == k and q == G.rep[G.e]) else 0)
                else:
                    t = 2 * u
                if cnt[q] != t: return False
    return True

def check_full(G, T, sameline, n, u):
    """full check in Z[Hbar] of an array of subsets T[i][j] of Hbar."""
    R = len(T); C = len(T[0])
    for i in range(R):
        for k in range(R):
            cnt = [0] * G.N
            for j in range(C):
                for p in T[i][j]:
                    for q in T[k][j]:
                        cnt[G.mul[G.inv[p]][q]] += 1
            for h in range(G.N):
                inW = h in (G.e, G.z)
                if sameline(i, k):
                    t = (0 if inW else u) + (n if (i == k and h == G.e) else 0)
                else:
                    t = u
                if cnt[h] != t: return False
    return True

class Stage2:
    def __init__(s, G, supp, sameline, n, u, order=None, verbose=False):
        s.G = G; s.R = len(supp); s.C = len(supp[0]); s.n = n; s.u = u
        s.order = order or list(range(s.R))
        s.supp = supp; s.sameline = sameline
        # elements of each row: (column, coset rep)
        s.E = [[(j, p) for j in range(s.C) for p in sorted(supp[i][j])] for i in range(s.R)]
        s.L = [len(e) for e in s.E]
        nq = len(G.cos); s.qi = {q: t for t, q in enumerate(G.cos)}
        # pair tensors: Cmat[i][k][q] (L_i x L_k): coefficient of y_e x_e' in (odd part at coset q) of sum_j T_i^{-1} T_k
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
        # gauge: spanning forest of the bipartite graph rows/columns (z-translations of rows and columns)
        par = list(range(s.R + s.C))
        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        s.fixed = [[] for _ in range(s.R)]
        for i in s.order:
            for a, (j, p) in enumerate(s.E[i]):
                if a > 0 and s.E[i][a - 1][0] == j: continue      # first element of the cell only
                ri, cj = find(i), find(s.R + j)
                if ri != cj:
                    par[ri] = cj; s.fixed[i].append(a)
        # candidates of each row: sign vectors satisfying the self equations
        s.cand = []
        for i in range(s.R):
            free = [a for a in range(s.L[i]) if a not in s.fixed[i]]
            nf = len(free)
            X = np.ones((1 << nf, s.L[i]), dtype=np.int32)
            ar = np.arange(1 << nf)
            for t, a in enumerate(free):
                X[:, a] = 1 - 2 * ((ar >> t) & 1)
            ok = np.ones(len(X), dtype=bool)
            for q in G.cos:
                if q == G.rep[G.e]: continue          # coefficient at the trivial coset: L_i - 0 = n/u... checked by supports
                val = np.einsum('ra,ab,rb->r', X, s.Cm[i, i][s.qi[q]], X)
                ok &= (val == 0)
            s.cand.append(X[ok].astype(np.int8))
            if verbose: print("row", i, "L", s.L[i], "free", nf, "self-valid", int(ok.sum()), flush=True)
        s.nodes = [0] * (s.R + 1); s.sols = []; s.maxdepth = 0

    def run(s, maxsols=1000):
        s._dfs(0, {i: s.cand[i] for i in range(s.R)}, {}, maxsols)
        return len(s.sols)

    def _dfs(s, d, cands, chosen, maxsols):
        s.nodes[d] += 1
        if d > s.maxdepth: s.maxdepth = d
        if d == s.R:
            if len(s.sols) < maxsols: s.sols.append({i: chosen[i].copy() for i in chosen})
            else: s.sols.append(None)
            return
        k = s.order[d]
        rest = s.order[d + 1:]
        for x in cands[k]:
            x32 = x.astype(np.int32)
            new = {}; dead = False
            for i in rest:
                # y = x (row k), new row i:  sum_e,e' x_e X_e' Cm[k,i][q][e][e'] = 0 for all q
                A = np.einsum('a,qab->qb', x32, s.Cm[k, i])           # (nq, L_i)
                v = cands[i].astype(np.int32) @ A.T                    # (cand, nq)
                keep = ~v.any(axis=1)
                if not keep.any(): dead = True; break
                new[i] = cands[i][keep]
            if dead: continue
            chosen[k] = x
            s._dfs(d + 1, new, chosen, maxsols)
            del chosen[k]

    def lift(s, sol):
        """signs -> array of subsets of Hbar"""
        G = s.G
        T = [[set() for _ in range(s.C)] for _ in range(s.R)]
        for i in range(s.R):
            for a, (j, p) in enumerate(s.E[i]):
                T[i][j].add(p if sol[i][a] == 1 else G.mul[p][G.z])
        return T

def supp20(M):
    """n = 20: 4x4 array M of subsets of Z5 (bitmasks) -> 8x8 supports as cosets of <5> in Z10."""
    G, els = cyc((10,), (5,))
    def cosets(mask): return {G.rep[q] for q in range(5) if mask >> q & 1} | set()
    supp = [[None] * 8 for _ in range(8)]
    for a in range(4):
        for b in range(2):
            for a2 in range(4):
                for b2 in range(2):
                    m = M[a][a2] if b == b2 else 31 ^ M[a][a2]
                    # coset q (in Z5) <-> elements {x in Z10 : x mod 5 = q}
                    supp[2 * a + b][2 * a2 + b2] = {min(q, q + 5) for q in range(5) if m >> q & 1}
    return G, supp

if __name__ == "__main__":
    t0 = time.time()
    tot = 0
    for ln, line in enumerate(open("st1_all.txt")):
        v = list(map(int, line.split()))
        M = [v[4 * i:4 * i + 4] for i in range(4)]
        G, supp = supp20(M)
        same = lambda i, k: i // 2 == k // 2
        assert check_even(G, supp, same, 20, 5)
        order = [0, 2, 4, 6, 1, 3, 5, 7]
        S = Stage2(G, supp, same, 20, 5, order=order)
        ns = S.run()
        tot += ns
        print("structure", ln, "M", v, "self-valid", [len(c) for c in S.cand], "nodes by depth", S.nodes,
              "max depth", S.maxdepth, "solutions", ns, "t=%.0fs" % (time.time() - t0), flush=True)
        for sol in S.sols[:3]:
            if sol is not None:
                T = S.lift(sol); assert check_full(G, T, same, 20, 5)
                print("  SOL", [[sorted(c) for c in r] for r in T])
    print("TOTAL solutions", tot)
