# Independent check (Python) of the number of rows 2 for a sample of rows 1.
#   python chk_rows2.py rowsfile logprefix nsample seed
# All class functions f compatible with row 1 (any value at position 0; numpy/dictionary join as in chk_r3.py),
# then all sets of 4 with different values everywhere and all correlations (u != 0) equal to 5.  Compare with rows= in the log.
import sys, itertools, random, glob
import numpy as np
import chk_r3_lib as L
h, B, lam = 5, 4, 5
rows = [list(map(int, l.split()))[1:] for l in open(sys.argv[1])]
log = {}
for fn in glob.glob(sys.argv[2] + "*.log"):
    for l in open(fn):
        if l.startswith("item"):
            p = l.split(); log[int(p[1])] = (int(p[2].split("=")[1]), int(p[3].split("=")[1]), int(p[5].split("=")[1]))
rnd = random.Random(int(sys.argv[4]))
pos = [i for i in sorted(log) if log[i][2] > 0]; cand = [i for i in sorted(log) if log[i][1] >= 4 and log[i][2] == 0]
n = int(sys.argv[3]); idx = rnd.sample(pos, min(n, len(pos))) + rnd.sample(cand, min(n, len(cand)))
def corr(f, g, u): return sum(1 for b in range(B) for k in range(h) if f[b*h+k] == g[b*h+(k-u) % h])
ok = True
for it in idx:
    fs = []
    for v0 in range(4): fs += L.classes_f0(rows[it], v0)
    fs = [f for f in fs if all(corr(f, f, u) == lam for u in range(1, h))]
    m = len(fs)
    comp = [[all(a != b for a, b in zip(fs[x], fs[y])) and all(corr(fs[x], fs[y], u) == lam for u in range(1, h)) for y in range(m)] for x in range(m)]
    cnt = 0
    for a in range(m):
        for b in range(a+1, m):
            if comp[a][b]:
                for c in range(b+1, m):
                    if comp[a][c] and comp[b][c]:
                        for d in range(c+1, m):
                            if comp[a][d] and comp[b][d] and comp[c][d]: cnt += 1
    good = cnt == log[it][2]; ok &= good
    print("item", it, "self-ok classes", m, "rows 2 (python)", cnt, "| log rows", log[it][2], "OK" if good else "MISMATCH")
print("ALL OK" if ok else "FAILED")
