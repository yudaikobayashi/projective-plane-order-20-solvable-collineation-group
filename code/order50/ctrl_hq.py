# ctrl_hq.py -- positive control for hq.py (lift from Hbar to H = Hbar x U): PG(2,8), H = <g> x U = Z4 x Z2,
# g = M(a,0,d), g^2 = M(0,ad,0) = z, U = {1, M(0,b0,0)} elations (c,l).  All blocks are U-blocks (W' = W = <z> x U).
import itertools, random, sys
from elq import Grp, cyc
from hq import Lift, check_H
from ctrl import gf
def run(a, d, b0, seed):
    q, fm = gf(3, 0b1011)
    def hm(x, y): return (x[0] ^ y[0], x[1] ^ y[1] ^ fm(x[0], y[2]), x[2] ^ y[2])
    g = (a, 0, d); z = fm(a, d); assert b0 not in (0, z)
    def gp(k):
        r = (0, 0, 0)
        for _ in range(k): r = hm(r, g)
        return r
    H = {(k, lam): hm(gp(k), (0, b0 * lam, 0)) for k in range(4) for lam in range(2)}
    assert len(set(H.values())) == 8
    G, els = cyc((4,), (2,))
    def actp(h, p): return (p[0] ^ fm(h[0], p[1]) ^ h[1], p[1] ^ h[2])
    def inc(p, L): return p[0] == (fm(L[0], p[1]) ^ L[1])
    rnd = random.Random(seed)
    Wel = [H[(0, 0)], H[(0, 1)], H[(2, 0)], H[(2, 1)]]
    ok = True; nfound = 0
    # line orbits
    lines = [(be, ga) for be in range(q) for ga in range(q)]
    def actl(h, L): return (L[0] ^ h[0], fm(L[0] ^ h[0], h[2]) ^ L[1] ^ h[1])
    cols = []; seen = set(); bycol = {}
    for be in range(q):
        for ga in range(q):
            if (be, ga) in seen: continue
            orb = {actl(h, (be, ga)) for h in H.values()}; seen |= orb
    # choose base points R: beta orbits {be, be^a}; lines through R: two W-orbits
    seenb = set()
    for be in range(q):
        if be in seenb: continue
        seenb |= {be, be ^ a}
        sl = set()
        for ga in range(q):
            if (be, ga) in sl: continue
            sl |= {actl(w, (be, ga)) for w in Wel}
            cols.append(actl(rnd.choice(Wel), (be, ga)))
    assert len(cols) == 8
    seeny = set()
    for y0 in range(q):
        if y0 in seeny: continue
        seeny |= {y0, y0 ^ d}
        pts = []; sp = set()
        for x0 in range(q):
            if (x0, y0) in sp: continue
            sp |= {actp(w, (x0, y0)) for w in Wel}
            pts.append(actp(rnd.choice(Wel), (x0, y0)))
        assert len(pts) == 2
        rows = [[[] for _ in range(8)] for _ in range(2)]; lams = [[[] for _ in range(8)] for _ in range(2)]
        for e in range(2):
            for j, L in enumerate(cols):
                for (k, lam), h in sorted(H.items()):
                    if inc(actp(h, pts[e]), L): rows[e][j].append(k); lams[e][j].append(lam)
        okm = check_H(G, 2, rows, lams, {0, 2})
        Lf = Lift(G, 2, 8, [[j] for j in range(8)])
        L1 = Lf.lifts(rows[0], True, False)
        # the real lam of row 1, gauged
        real1 = [[(v - c[0]) % 2 for v in c] if c else [] for c in lams[0]]
        in1 = real1 in L1
        tot = 0; realfound = False
        for lam1 in L1:
            L2 = Lf.lifts(rows[1], False, False, cross=(rows[0], lam1))
            tot += len(L2)
            for l2 in L2: assert check_H(G, 2, rows, [lam1, l2], {0, 2})
            if lam1 == real1:
                # real row 2 with the column gauge of row 1 applied
                r2 = [[(v - (lams[0][j][0] if lams[0][j] else 0)) % 2 for v in lams[1][j]] for j in range(8)]
                realfound = r2 in L2
        print(" a=%d d=%d b0=%d line y=%d: model (iii) over H holds: %s; lifts of row 1: %d (real one found: %s); row pairs: %d (real one found: %s)"
              % (a, d, b0, y0, okm, len(L1), in1, tot, realfound))
        ok &= okm and in1 and realfound
    return ok
if __name__ == "__main__":
    res = [run(1, 2, 1, 0), run(1, 2, 3, 1), run(3, 5, 1, 2), run(2, 6, 3, 3)]
    print("ALL OK:", all(res))
