# ctrl_row2.py -- positive control for row2.cpp (q = 2, u = 2): PG(2,8), H = Z4 x Z2; the real row 2 must be found from the real row 1.
import subprocess, random, os
from ctrl import gf
def run(a, d, b0, seed):
    q, fm = gf(3, 0b1011)
    def hm(x, y): return (x[0] ^ y[0], x[1] ^ y[1] ^ fm(x[0], y[2]), x[2] ^ y[2])
    g = (a, 0, d)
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
    ok = True; seeny = set()
    for y0 in range(q):
        if y0 in seeny: continue
        seeny |= {y0, y0 ^ d}; pts = []; sp = set()
        for x0 in range(q):
            if (x0, y0) in sp: continue
            sp |= {actp(w, (x0, y0)) for w in Wel}; pts.append(actp(rnd.choice(Wel), (x0, y0)))
        def row(p): return [[(k, lam) for (k, lam), h in sorted(H.items()) if inc(actp(h, p), L)] for L in cols]
        r1, r2 = row(pts[0]), row(pts[1])
        open("c2_rows1.txt", "w").write("0 ctrl | " + " ".join(["-1"] * 8) + " | " + ";".join(" ".join("%d.%d" % e for e in c) for c in r1) + "\n")
        if os.path.exists("c2_sol.txt"): os.remove("c2_sol.txt")
        subprocess.run(["./row2b.exe", "c2_rows1.txt", "c2_sol.txt", "0", "1", "2", "2"], capture_output=True, text=True)
        found = set()
        for l in open("c2_sol.txt"):
            t = l.split()[2:]
            found.add(frozenset((int(x.split(":")[0]), int(x.split(":")[1].split(".")[0]), int(x.split(".")[1])) for x in t))
        real = frozenset((j, k, l) for j in range(8) for (k, l) in r2[j])
        print(" a=%d d=%d b0=%d y0=%d: rows 2 found: %d, real row 2 among them: %s" % (a, d, b0, y0, len(found), real in found))
        ok &= real in found
    return ok
print("ALL OK:", all([run(1, 2, 1, 0), run(1, 2, 3, 1), run(3, 5, 1, 2), run(2, 6, 3, 5)]))
