# ctrl_row3.py -- positive control for row3.cpp (and row2.cpp is not usable here: it is written for Z10 x Z5).
# PG(2,8), H = <g> x U = Z4 x Z2 (as in ctrl_hq.py).  Rows 1,2 on one orbit of lines through c, the real row 3
# (a point on another orbit) must be found by row3.exe (q = 2, u = 2).
import subprocess, random, os
from ctrl import gf
def run(a, d, b0, seed):
    q, fm = gf(3, 0b1011)
    def hm(x, y): return (x[0] ^ y[0], x[1] ^ y[1] ^ fm(x[0], y[2]), x[2] ^ y[2])
    g = (a, 0, d); z = fm(a, d)
    def gp(k):
        r = (0, 0, 0)
        for _ in range(k): r = hm(r, g)
        return r
    H = {(k, lam): hm(gp(k), (0, b0 * lam, 0)) for k in range(4) for lam in range(2)}
    def actp(h, p): return (p[0] ^ fm(h[0], p[1]) ^ h[1], p[1] ^ h[2])
    def actl(h, L): return (L[0] ^ h[0], fm(L[0] ^ h[0], h[2]) ^ L[1] ^ h[1])
    def inc(p, L): return p[0] == (fm(L[0], p[1]) ^ L[1])
    rnd = random.Random(seed)
    Wel = [H[(0, 0)], H[(0, 1)], H[(2, 0)], H[(2, 1)]]
    cols = []; seenb = set()
    for be in range(q):
        if be in seenb: continue
        seenb |= {be, be ^ a}; sl = set()
        for ga in range(q):
            if (be, ga) in sl: continue
            sl |= {actl(w, (be, ga)) for w in Wel}; cols.append(actl(rnd.choice(Wel), (be, ga)))
    orbs = []; seeny = set()
    for y0 in range(q):
        if y0 in seeny: continue
        seeny |= {y0, y0 ^ d}; pts = []; sp = set()
        for x0 in range(q):
            if (x0, y0) in sp: continue
            sp |= {actp(w, (x0, y0)) for w in Wel}; pts.append(actp(rnd.choice(Wel), (x0, y0)))
        orbs.append(pts)
    def row(p): return [[(k, lam) for (k, lam), h in sorted(H.items()) if inc(actp(h, p), L)] for L in cols]
    ok = True
    for A in range(4):
        r1, r2 = row(orbs[A][0]), row(orbs[A][1])
        open("c3_rows1.txt", "w").write("0 ctrl | " + " ".join(["-1"] * 8) + " | " + ";".join(" ".join("%d.%d" % e for e in c) for c in r1) + "\n")
        open("c3_sol.txt", "w").write("SOL 1 " + " ".join("%d:%d.%d" % (j, k, l) for j in range(8) for (k, l) in r2[j]) + "\n")
        if os.path.exists("c3_out.txt"): os.remove("c3_out.txt")
        out = subprocess.run(["./row3.exe", "c3_rows1.txt", "c3_sol.txt", "c3_out.txt", "2", "2", "nogauge"], capture_output=True, text=True).stdout
        found = set()
        for l in open("c3_out.txt"):
            t = l.split()[3:]
            found.add(frozenset((int(x.split(":")[0]), int(x.split(":")[1].split(".")[0]), int(x.split(".")[1])) for x in t))
        for B in range(4):
            if B == A: continue
            for p in orbs[B]:
                r3 = row(p); key = frozenset((j, k, l) for j in range(8) for (k, l) in r3[j])
                ok &= key in found
        print(" a=%d d=%d b0=%d orbit %d: rows 3 found by row3.exe: %d; all 6 real rows 3 among them: %s" % (a, d, b0, A, len(found), all(frozenset((j, k, l) for j in range(8) for (k, l) in row(p)[j]) in found for B in range(4) if B != A for p in orbs[B])))
    return ok
print("ALL OK:", all([run(1, 2, 1, 0), run(1, 2, 3, 1), run(3, 5, 1, 2)]))
