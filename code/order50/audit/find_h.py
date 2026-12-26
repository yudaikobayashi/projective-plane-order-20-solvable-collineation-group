# find_h.py MAXO -- abelian subgroups H of order MAXO (32 or 16) of S (Hall(16), |S| = 4096) fixing a flag (c, l_inf),
# semiregular on the affine points and on the lines not through c, generated from an element fixing some but not all
# lines through c.  MAXO = 32: the HQ shape (all stabilisers of order 8) is looked for at every c.
# MAXO = 16: the groups at c = the class of GF(4)^2 are written to found_h.pkl (input of ctrl_eq.py).
import numpy as np, itertools, sys, pickle, time
from hall16 import *
t0 = time.time()
els = [(k, a, s, t) for k in range(4) for a in F4 for s in range(16) for t in range(16)]
eid = {e: i for i, e in enumerate(els)}
def comp(g2, g1):
    k1, a1, s1, t1 = g1; k2, a2, s2, t2 = g2
    return ((k1 + k2) % 4, FR[k2][a1] ^ a2, FR[k2][s1] ^ s2, FR[k2][t1] ^ MT[a2][FR[k2][s1]] ^ t2)
P = np.array([elem_perm(*e) for e in els], dtype=np.int16)
# sanity: comp agrees with permutations
import random
random.seed(1)
for _ in range(200):
    g1 = random.choice(els); g2 = random.choice(els)
    assert (P[eid[g2]][P[eid[g1]]] == P[eid[comp(g2, g1)]]).all()
LN = np.array(lines, dtype=np.int16)                         # 272 x 16
key = {L: i for i, L in enumerate(lines)}
# line images through a hash: use min point and second min? simpler: sorted tuple lookup
def lperm(i):
    img = np.sort(P[i][LN], axis=1)
    return np.array([key[tuple(r)] for r in img], dtype=np.int16)
LP = np.array([lperm(i) for i in range(len(els))])
linfid = np.array([infid[c] for c in linf])
fixpt = (P == np.arange(256)).sum(axis=1)
print("perms built %.0fs" % (time.time() - t0)); sys.stdout.flush()
ident = eid[(0, 0, 0, 0)]
res = []; MAXO = int(sys.argv[1])
for c in range(17):
    thr = linfid == c                                       # lines through c
    # element fixes c iff it maps lines through c to lines through c
    fixc = np.array([thr[LP[i][thr]].all() for i in range(len(els))])
    fixline_off = ((LP == np.arange(272)) & ~thr).sum(axis=1)
    good = [i for i in range(len(els)) if i != ident and fixpt[i] == 0 and fixc[i] and fixline_off[i] == 0]
    goodset = set(good)
    # interesting elements: fix some but not all lines through c
    nfl = {i: int(((LP[i] == np.arange(272)) & thr).sum()) for i in good}
    print("c", infpts[c], "good", len(good), "hist fixed c-lines", sorted({v: list(nfl.values()).count(v) for v in set(nfl.values())}.items())); sys.stdout.flush()
    def closure(gens):
        S = {ident}; fr = [ident]
        while fr:
            nf = []
            for x in fr:
                for g in gens:
                    y = eid[comp(els[g], els[x])]
                    if y not in S: S.add(y); nf.append(y)
            fr = nf
            if len(S) > MAXO: return None
        return frozenset(S)
    commute = lambda x, y: comp(els[x], els[y]) == comp(els[y], els[x])
    level = {}
    for g in good:
        if nfl[g] in (0, 16): continue                       # start from an element with 0 < fixed c-lines < 16
        S = closure([g])
        if S and S <= goodset | {ident}: level[S] = [g]
    found = []
    for rnd in range(5):
        nxt = {}
        for S, gens in level.items():
            if len(S) == MAXO:
                found.append(S); continue
            for g in good:
                if g in S: continue
                if not all(commute(g, h) for h in gens): continue
                T = closure(gens + [g])
                if T is None or not T <= goodset | {ident}: continue
                if T not in nxt: nxt[T] = gens + [g]
        print("  round", rnd, "subgroups", len(level), "->", len(nxt), "found32", len(found), "%.0fs" % (time.time() - t0)); sys.stdout.flush()
        level = nxt
        if not level: break
    found = list(set(found))
    for S in found:
        Sl = sorted(S)
        # stabilisers
        clines = np.where(thr)[0]
        Wl = {int(m): frozenset(i for i in Sl if LP[i][m] == m) for m in clines}
        # points of l - {c}: element fixes point R iff maps a line through R to a line through R
        Wp = {}
        for R in range(17):
            if R == c: continue
            L0 = int(np.where(linfid == R)[0][0])
            Wp[R] = frozenset(i for i in Sl if linfid[LP[i][L0]] == R)
        szl = sorted(len(v) for v in Wl.values()); szp = sorted(len(v) for v in Wp.values())
        if szl == [8] * 16 and szp == [8] * 16 or (MAXO==16 and set(szl)|set(szp) <= {4,8,16} and c == infid[("d",1)]):
            diff = len(set(Wl.values()) | set(Wp.values())) > 1
            res.append((c, Sl, len(set(Wl.values())), len(set(Wp.values())), len(set(Wl.values()) | set(Wp.values())))); print("   shape", szl, szp, res[-1][2:])
    print("c", infpts[c], "abelian order-32 semiregular:", len(found), "of HQ shape:", sum(1 for r in res if r[0] == c),
          "with >1 distinct stabiliser:", sum(1 for r in res if r[0] == c and r[4] > 1)); sys.stdout.flush()
    if any(r[0] == c and r[4] > 1 for r in res) : pass
pickle.dump((els, res), open("found_h.pkl", "wb"))
print("total HQ-shape groups", len(res), "with distinct stabilisers", sum(1 for r in res if r[4] > 1))
