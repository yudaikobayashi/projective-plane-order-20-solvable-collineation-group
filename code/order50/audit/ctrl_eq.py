# ctrl_eq.py (audit_order50) -- positive control of the equations (i), (ii), (iii) of model HQ in a plane where the
# stabilisers of the lines through c and of the points of l differ (impossible in a Desarguesian plane):
# Hall plane of order 16, abelian groups H of order 16 fixing the flag (c, l_inf), semiregular off l and on the lines
# not through c (found by find_h.py 16).  General shape: W_k = stabiliser of the line m_k through c (rows (k,eps):
# the W_k-orbits on m_k - {c}), W'_b = stabiliser of the point R_b of l (columns (b,beta): the W'_b-orbits on the lines
# != l through R_b).  D_ij = {h : h x_i in L_j}.
import pickle, random, numpy as np, sys
from hall16 import *
els, res = pickle.load(open("found_h.pkl", "rb"))
def comp(g2, g1):
    k1, a1, s1, t1 = g1; k2, a2, s2, t2 = g2
    return ((k1 + k2) % 4, FR[k2][a1] ^ a2, FR[k2][s1] ^ s2, FR[k2][t1] ^ MT[a2][FR[k2][s1]] ^ t2)
eid = {e: i for i, e in enumerate(els)}
random.seed(20261227)
linfid = [infid[c] for c in linf]
nok = 0; nmixed = 0; ncase = 0; shapes = {}
for (c, Sl, nW, nWp, nall) in res:
    H = [els[i] for i in Sl]; hid = {h: i for i, h in enumerate(H)}; N = len(H)
    P = [elem_perm(*h) for h in H]
    mul = [[hid[comp(a, b)] for b in H] for a in H]            # a after b ; H abelian
    assert all(mul[a][b] == mul[b][a] for a in range(N) for b in range(N))
    e = hid[(0, 0, 0, 0)]; inv = [next(b for b in range(N) if mul[a][b] == e) for a in range(N)]
    LP = [[LID[tuple(sorted(P[h][p] for p in lines[i]))] for i in range(272)] for h in range(N)]
    # semiregularity
    assert all(P[h][p] != p for h in range(N) if h != e for p in range(256))
    assert all(LP[h][i] != i for h in range(N) if h != e for i in range(272) if linfid[i] != c)
    # rows
    rowsx = []; rowW = []; rowk = []
    seen = set(); k = 0
    for m in [i for i in range(272) if linfid[i] == c]:
        if m in seen: continue
        seen |= {LP[h][m] for h in range(N)}
        m0 = random.choice(sorted({LP[h][m] for h in range(N)}))
        W = frozenset(h for h in range(N) if LP[h][m0] == m0)
        left = set(lines[m0])
        while left:
            x = random.choice(sorted(left)); left -= {P[w][x] for w in W}
            rowsx.append(x); rowW.append(W); rowk.append(k)
        k += 1
    cols = []; colW = []; colb = []
    b = 0
    for R in range(17):
        if R == c: continue
        # H-orbit of the point R of l: via images of a line through R
        L0 = next(i for i in range(272) if linfid[i] == R)
        orbR = {linfid[LP[h][L0]] for h in range(N)}
        if min(orbR) != R: continue
        R0 = random.choice(sorted(orbR))
        Wp = frozenset(h for h in range(N) if linfid[LP[h][next(i for i in range(272) if linfid[i] == R0)]] == R0)
        left = {i for i in range(272) if linfid[i] == R0}
        while left:
            L = random.choice(sorted(left)); left -= {LP[w][L] for w in Wp}
            cols.append(L); colW.append(Wp); colb.append(b)
        b += 1
    D = [[frozenset(h for h in range(N) if P[h][x] in lines[L]) for L in cols] for x in rowsx]
    def transversal(S, W):
        S = list(S); return len(S) * len(W) == N and len({frozenset(mul[s][w] for w in W) for s in S}) == len(S)
    ok = True
    # (i)
    for kk in set(rowk):
        rr = [i for i in range(len(rowsx)) if rowk[i] == kk]
        for j in range(len(cols)):
            U = [h for i in rr for h in D[i][j]]
            ok &= len(U) == len(set(U)) and transversal(U, rowW[rr[0]])
    # (ii)
    for i in range(len(rowsx)):
        for bb in set(colb):
            U = [h for j in range(len(cols)) if colb[j] == bb for h in D[i][j]]
            Wp = next(colW[j] for j in range(len(cols)) if colb[j] == bb)
            ok &= len(U) == len(set(U)) and transversal(U, Wp)
            if Wp != rowW[i]: nmixed += 1
    # (iii)
    for i in range(len(rowsx)):
        for i2 in range(len(rowsx)):
            cnt = [0] * N
            for j in range(len(cols)):
                for h in D[i][j]:
                    for h2 in D[i2][j]: cnt[mul[inv[h]][h2]] += 1
            for g in range(N):
                want = 1
                if rowk[i] == rowk[i2] and g in rowW[i]: want = 0
                if i == i2 and g == e: want = 16
                ok &= cnt[g] == want
    ncase += 1; nok += ok
    sh = (tuple(sorted(len(w) for w in rowW)), tuple(sorted(len(w) for w in colW)))
    shapes[sh] = shapes.get(sh, 0) + 1
print("groups", ncase, "all equations hold:", nok, "; (row, block) pairs with W'_b != W_k checked:", nmixed)
for sh, n in sorted(shapes.items()): print("  rows |W_k|:", sh[0], " columns |W'_b|:", sh[1], " x", n)
