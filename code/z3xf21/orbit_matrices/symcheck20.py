"""Symbolic check: every equation imposed by z3sym20.py (row eqs with its target functions, column eqs col_residuals,
kappa/eta eqs t_K) is an orbit equation of N, generated here independently from the N-orbit incidence template
(NOTES.md sec. 2.3), and conversely every orbit equation of N is identically 0 or a multiple of an imposed one.
Orbit equation (points O,O'): sum_X b(O,X) a(O',X) = |O'| + n[O=O'],  b(O,X) = |X| a(O,X)/|O|;  lines dually.
Run for e = 0 and e = 1.  usage: python -I symcheck20.py"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import idle
import sympy as sp
import z3sym20 as Z
n, NR = 20, 6
b = [[[sp.Symbol(f"b{i}{j}{d}") for d in range(3)] for j in range(NR)] for i in range(NR)]
kap = [[sp.Symbol(f"k{i}{u}") for u in range(3)] for i in range(NR)]
eta = [[sp.Symbol(f"h{j}{u}") for u in range(3)] for j in range(NR)]
C = [sum(kap[i]) for i in range(NR)]; W = [sum(eta[j]) for j in range(NR)]

def template(e):
    P = [("P",)] + [("A", d) for d in range(3)] + [("W", d) for d in range(3)] + [("R", i, t) for i in range(NR) for t in range(3)]
    L = [("L",)] + [("Pi", c) for c in range(3)] + [("La", c) for c in range(3)] + [("T", j, d) for j in range(NR) for d in range(3)]
    size = {("P",): 1, ("L",): 1}
    for o in P[1:7] + L[1:7]: size[o] = 7
    for o in P[7:] + L[7:]: size[o] = 21
    def typ(o): return o[-1]
    def a(O, X):
        if X == ("L",): return 7 if O[0] == "A" else 0
        if O == ("P",): return 1 if X[0] == "Pi" else 0
        if O[0] == "A":
            if X[0] in ("Pi", "La"): return int(O[1] == X[1])
            return int(O[1] == typ(X))                                   # regular line meets L in a point of A^{type}
        if O[0] == "W":
            if X[0] == "Pi": return int(O[1] == X[1])                     # line P R (R in A^c) carries omega(R) in W^c
            if X[0] == "La": return 3 * e if O[1] == X[1] else 1          # Fano plane Fix(x): lambda^c = {R^c, w^{c+1}, w^{c+2}}
            j, dd = X[1], X[2]; return eta[j][(O[1] - dd) % 3]            # y_c(T_j^d) = eta_{c-d}(j)
        i, t = O[1], O[2]
        if X[0] == "Pi": return 3 * int(t == X[1])
        if X[0] == "La": return 3 * kap[i][(X[1] - t) % 3]               # k_c(R_i^t) = kappa_{c-t}(i)
        j, dd = X[1], X[2]; return b[i][j][(dd - t) % 3]                  # m(R_i^t, T_j^d) = b_ij(d-t)
    return P, L, size, a

def generic(e):
    P, L, size, a = template(e)
    eqs = []
    for O in P:
        for O2 in P:
            eqs.append((("pt", O, O2), sp.expand(sum(sp.Rational(size[X], size[O]) * a(O, X) * a(O2, X) for X in L) - size[O2] - n * (O == O2))))
    for X in L:
        for X2 in L:
            eqs.append((("ln", X, X2), sp.expand(sum(a(O, X) * sp.Rational(size[X2], size[O]) * a(O, X2) for O in P) - size[X2] - n * (X == X2))))
    return eqs

def hand(e):
    out = []
    tk, tsq, tcr = Z.t_K(e)
    for u in range(3):
        out.append((("K1k", u), sum(kap[i][u] for i in range(NR)) - tk[u]))
        out.append((("K1h", u), sum(eta[j][u] for j in range(NR)) - tk[u]))
    out.append((("K2k",), sum(x * x for r in kap for x in r) - tsq)); out.append((("K2h",), sum(x * x for r in eta for x in r) - tsq))
    out.append((("K3k",), sum(r[0] * r[1] + r[1] * r[2] + r[2] * r[0] for r in kap) - tcr))
    out.append((("K3h",), sum(r[0] * r[1] + r[1] * r[2] + r[2] * r[0] for r in eta) - tcr))
    for i in range(NR):
        for d in range(3): out.append((("E1", i, d), sum(b[i][j][d] for j in range(NR)) - Z.t_E1(kap[i], d)))
        out.append((("E4d", i), sum(b[i][j][d] ** 2 for j in range(NR) for d in range(3)) - Z.t_E4d(kap[i])))
        for c in range(3): out.append((("E2", i, c), sum(b[i][j][d] * eta[j][(c - d) % 3] for j in range(NR) for d in range(3)) - Z.t_E2(kap[i], C[i], e, c)))
        for ip in range(NR):
            for s in range(3):
                if ip == i and s == 0: continue
                out.append((("E4", i, ip, s), sum(b[i][j][d] * b[ip][j][(d - s) % 3] for j in range(NR) for d in range(3)) - Z.t_E4(kap[i], kap[ip], s)))
    for r in Z.col_residuals(b, kap, eta, e, W): out.append(((r[0], r[1], r[2]), r[3]))
    return out

def prop(h, g):
    """h == lam * g identically for a rational lam != 0 ?"""
    h, g = sp.expand(h), sp.expand(g)
    if g == 0: return h == 0
    gt = sp.Poly(g, *g.free_symbols).terms() if g.free_symbols else [((), g)]
    m, cg = gt[0]
    hc = sp.Poly(h, *g.free_symbols).as_dict().get(m, 0) if g.free_symbols else h
    if hc == 0: return False
    lam = sp.Rational(hc) / sp.Rational(cg)
    return sp.expand(h - lam * g) == 0

for e in (0, 1):
    G = generic(e); H = hand(e)
    nz = [(k, g) for k, g in G if g != 0]
    # index generic eqs by their set of symbols for speed
    bysym = {}
    for k, g in nz: bysym.setdefault(frozenset(g.free_symbols), []).append((k, g))
    bad = 0
    for k, h in H:
        ok = any(prop(h, g) for _, g in bysym.get(frozenset(sp.expand(h).free_symbols), []))
        if not ok: bad += 1; print("e", e, "hand eq not an orbit equation:", k)
    # converse: every nonzero generic equation is a multiple of a hand one
    hsym = {}
    for k, h in H: hsym.setdefault(frozenset(sp.expand(h).free_symbols), []).append((k, h))
    bad2 = 0
    for k, g in nz:
        if not any(prop(g, h) for _, h in hsym.get(frozenset(g.free_symbols), [])):
            if not g.free_symbols: print("e", e, "constant orbit equation fails:", k, g)
            else: print("e", e, "orbit equation not imposed:", k)
            bad2 += 1
    print(f"e={e}: generic eqs {len(G)} (identically 0: {len(G)-len(nz)}), hand eqs {len(H)}; hand not generic: {bad}; generic not covered: {bad2}", flush=True)
