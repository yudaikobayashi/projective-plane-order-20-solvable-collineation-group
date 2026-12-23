# hq.py -- one orbit of lines through c, the full group H = U x Hbar (|U| = u), lifted from the Hbar-level.
#
# Model HQ (n = 20: H = P x <z> = Z5 x Z10, P = Z5^2, U = U_a = P-stabiliser of a line m_0 != l through c, a_U >= 1,
#           W = U x <z> = H_{m_0}).
#   x_1, x_2 : representatives of the two W-orbits on m_0 - {c};  L_(b,beta) (b = 1..4, beta = 1,2): representatives of
#   the 8 H-orbits of lines not through c, L_(b,1), L_(b,2) through the same point R_b of l;  W'_b = H_{R_b} = U'_b x <z>.
#   D_(eps,j) = { h in H : h x_eps in L_j }.
#   (i)   D_(1,j) + D_(2,j) is a transversal of W in H.
#   (ii)  D_(eps,(b,1)) + D_(eps,(b,2)) is a transversal of W'_b in H.
#   (iii) sum_j D_(eps,j)^{-1} D_(eps',j) = 20*delta + (H - W)   in Z[H].
# H = U + V_0 + Z2, element (lam, v, e); Hbar = H/U = Z10 (h <-> (h mod 5, h mod 2)); U'_b = U ("U-block", a special
# column pair of the Z10-level) or U'_b = {(-c_b v, v)} ("V-block", parameter c_b in F5): then (ii) says that
# lam + c_b*v takes 5 different values on the 5 elements of the two cells.
# (iii) at the Z10-level is the equation of elq.py/gm.py; the lift: for every g in Z10 - <z> the 5 pairs with
# difference g have 5 different differences of lam (for the lists (1,1), (2,2), (1,2)).
#
# Usage: python hq.py ALPHA    (ALPHA = number of U-blocks = a_U; 1 or 2)   -> hq_a<ALPHA>.log
import numpy as np, sys, os, time, itertools
from elq import Grp, cyc, check_even, check_full
from gm import Stage2F, build

def cross5(m1, m2): return [sum(1 for a in range(5) if m1 >> a & 1 and m2 >> ((a + d) % 5) & 1) for d in range(5)]
def forms(al):
    """row-1 normal forms of one row pair: al special pairs (S, S^c), 4-al nonspecial pairs (A, B)"""
    spf = [1, 3, 5]
    nsf = [(1, 15), (3, 7), (3, 11), (5, 7), (5, 11)]
    out = []
    for sp in itertools.combinations_with_replacement(spf, al):
        for ns in itertools.combinations_with_replacement(nsf, 4 - al):
            r = []
            for s in sp: r += [s, 31 ^ s]
            for (a, b) in ns: r += [a, b]
            tot = [sum(cross5(m, m)[d] for m in r) for d in range(5)]
            if tot == [20, 10, 10, 10, 10]: out.append(tuple(r))
    return out

class Lift:
    """CSP for the U-coordinates.  G: Grp (Hbar); u = |U|; rows given as lists of cells (lists of elements of Hbar)."""
    def __init__(s, G, u, ncol, units, vcons=()):
        # units: list of lists of columns sharing the gauge (U-translation of the base lines)
        # vcons: list of (columns, c, vfun): lam + c*vfun(h) all different on the elements of these columns (per row)
        s.G = G; s.u = u; s.ncol = ncol; s.units = units; s.vcons = list(vcons)
        s.colv = {}
        for t, (cols, c, vf) in enumerate(s.vcons):
            for j in cols: s.colv[j] = t

    def lifts(s, row, fixed_first_of_units, fix_first, cross=None, limit=None):
        """all lam-vectors for `row` (list of cells).  cross = (row1, lam1) adds the (1,2)-constraints.
        Returns list of lam lists (per cell)."""
        G, u = s.G, s.u
        els = [(j, h) for j in range(s.ncol) for h in row[j]]
        n = len(els)
        fixed = set()
        if fixed_first_of_units:
            for un in s.units:
                for t, (j, h) in enumerate(els):
                    if j in un: fixed.add(t); break
        if fix_first: fixed.add(0)
        usedS = np.zeros((G.N, u), dtype=bool)                 # self differences (g, delta)
        usedX = np.zeros((G.N, u), dtype=bool)
        usedV = [np.zeros(u, dtype=bool) for _ in s.vcons]
        lam = [0] * n
        res = []
        if cross is not None:
            row1, lam1 = cross
        def rec(t):
            if limit is not None and len(res) >= limit: return
            if t == n:
                res.append(list(lam)); return
            j, h = els[t]
            for val in ([0] if t in fixed else range(u)):
                marks = []; ok = True
                # self: with the earlier elements of the same cell
                for t2 in range(t - 1, -1, -1):
                    j2, h2 = els[t2]
                    if j2 != j: break
                    g = G.mul[G.inv[h2]][h]; d = (val - lam[t2]) % u
                    gi = G.inv[g]; di = (-d) % u
                    if usedS[g, d] or usedS[gi, di] or (g == gi and d == di): ok = False; break
                    usedS[g, d] = True; usedS[gi, di] = True; marks.append((0, g, d)); marks.append((0, gi, di))
                if ok and j in s.colv:
                    tv = s.colv[j]; cols, c, vf = s.vcons[tv]
                    w = (val + c * vf(h)) % u
                    if usedV[tv][w]: ok = False
                    else: usedV[tv][w] = True; marks.append((1, tv, w))
                if ok and cross is not None:
                    for h1, l1 in zip(row1[j], lam1[j]):
                        g = G.mul[G.inv[h1]][h]; d = (val - l1) % u
                        if usedX[g, d]: ok = False; break
                        usedX[g, d] = True; marks.append((2, g, d))
                if ok:
                    lam[t] = val; rec(t + 1)
                for (k, a, b) in marks:
                    if k == 0: usedS[a, b] = False
                    elif k == 1: usedV[a][b] = False
                    else: usedX[a, b] = False
        rec(0)
        # per cell
        out = []
        for L in res:
            pc = [[] for _ in range(s.ncol)]
            for (j, h), v in zip(els, L): pc[j].append(v)
            out.append(pc)
        return out

def check_H(G, u, rows, lams, W):
    """full check of (iii) in Z[H], H = Hbar x Z_u, for the two rows; W = set of elements of Hbar in Wbar"""
    for a in range(2):
        for b in range(2):
            cnt = {}
            for j in range(len(rows[0])):
                for h1, l1 in zip(rows[a][j], lams[a][j]):
                    for h2, l2 in zip(rows[b][j], lams[b][j]):
                        k = (G.mul[G.inv[h1]][h2], (l2 - l1) % u); cnt[k] = cnt.get(k, 0) + 1
            for g in range(G.N):
                for d in range(u):
                    t = 0 if g in W else 1
                    if a == b and g == G.e and d == 0: t = sum(len(c) for c in rows[a])
                    elif g in W: t = 0
                    if cnt.get((g, d), 0) != t: return False
    return True

CONF = {  # c-parameters of the nonspecial pairs, by type
    1: {"(3,1): 000": (0, 0, 0), "(2,1,1): 001": (0, 0, 1), "(2,1,1): 010": (0, 1, 0), "(2,1,1): 100": (1, 0, 0),
        "(1,1,1,1): 012": (0, 1, 2), "(1,1,1,1): 013": (0, 1, 3), "(1,1,1,1): 014": (0, 1, 4)},
    2: {"(2,2): 00": (0, 0), "(2,1,1): 01": (0, 1)},
    3: {"(3,1): 0": (0,)},
}

if __name__ == "__main__":
    al = int(sys.argv[1])
    logn = "hq_a%d.log" % al
    done = set()
    if os.path.exists(logn):
        for l in open(logn):
            if l.startswith("F "): done.add(int(l.split()[1]))
    G, els = cyc((10,), (5,))
    same = lambda i, k: True
    vf = lambda h: h % 5
    units = [[j] for j in range(2 * al)] + [[2 * b, 2 * b + 1] for b in range(al, 4)]
    t0 = time.time()
    for fn, form in enumerate(forms(al)):
        if fn in done: continue
        G2, supp = build([list(form)], 1)
        assert check_even(G2, supp, same, 20, 5)
        S = Stage2F(G2, supp, same, 20, 5, order=[0, 1])
        stats = {}
        for name, cs in CONF[al].items():
            L = Lift(G, 5, 8, units, [([2 * b, 2 * b + 1], cs[b - al], vf) for b in range(al, 4)])
            n1 = 0; n1l = 0; n2 = 0; n2l = 0; sols = []
            for x in S.cand[0]:
                row1 = [[] for _ in range(8)]
                for a, (j, p) in enumerate(S.E[0]): row1[j].append(p if x[a] == 1 else (p + 5) % 10)
                n1 += 1
                L1 = L.lifts(row1, True, False)
                if not L1: continue
                n1l += len(L1)
                A = np.einsum('a,qab->qb', x.astype(np.int32), S.Cm[0, 1])
                keep = ~(S.cand[1].astype(np.int32) @ A.T).any(axis=1)
                rows2 = []
                for y in S.cand[1][keep]:
                    row2 = [[] for _ in range(8)]
                    for a, (j, p) in enumerate(S.E[1]): row2[j].append(p if y[a] == 1 else (p + 5) % 10)
                    rows2.append(row2)
                for lam1 in L1:
                    for row2 in rows2:
                        n2 += 1
                        L2 = L.lifts(row2, False, True, cross=(row1, lam1), limit=1)
                        if L2:
                            n2l += 1
                            assert check_H(G, 5, [row1, row2], [lam1, L2[0]], {0, 5})
                            sols.append((row1, lam1, row2, L2[0]))
            stats[name] = (n1, n1l, n2, n2l)
            with open(logn, "a") as f:
                f.write("C %d %s | row-1 (Z10) %d, lifted rows 1: %d, (row 1, row 2) tried %d, row pairs over H: %d | t %.0f\n"
                        % (fn, name, n1, n1l, n2, n2l, time.time() - t0))
                for sol in sols[:20]: f.write("PAIR %d %s %s\n" % (fn, name, sol))
        with open(logn, "a") as f:
            f.write("F %d form %s cand %s\n" % (fn, form, [len(c) for c in S.cand]))
