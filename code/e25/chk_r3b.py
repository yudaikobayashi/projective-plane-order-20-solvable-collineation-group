# Compare, array by array, the Python count of classes compatible with rows 1 and 2 (f(pos 0) = 0) with the e3 logs.
#   python chk_r3b.py r2_all.rows sample.rows
import sys, glob
import chk_r3_lib as L
import itertools
S4 = L.S4; h, B, lam = 5, 4, 5
def agree_ok(row, f):
    s = lambda b, k: S4[row[b*h + (k % h)]]
    return all(sum(1 for b in range(B) for k in range(h) if s(b, k+u)[i] == f[b*h+k]) == lam for u in range(h) for i in range(4))
def corr(f, g, u): return sum(1 for b in range(B) for k in range(h) if f[b*h+k] == g[b*h+(k-u) % h])
allr = open(sys.argv[1]).read().splitlines(); idx = {r: i for i, r in enumerate(allr)}
log = {}
for fn in glob.glob("e3_*.log"):
    for l in open(fn):
        if l.startswith("item"):
            p = l.split(); log[int(p[1])] = (int(p[2].split("=")[1]), int(p[3].split("=")[1]), int(p[5].split("=")[1]))
ok = True; n = 0; nz = 0
for ln in open(sys.argv[2]).read().splitlines():
    v = list(map(int, ln.split())); r1, r2 = v[1:21], v[21:41]
    fs = [f for f in L.classes_f0(r1) if agree_ok(r2, f)]
    ns = sum(1 for f in fs if all(corr(f, f, u) == lam for u in range(1, h)))
    it = idx[ln]; good = (len(fs), ns) == log[it][:2] and log[it][2] == 0; ok &= good; n += 1; nz += len(fs) > 0
    if len(fs) or not good: print("array", it, "python f0 =", len(fs), "self-ok =", ns, "| log", log[it], "OK" if good else "MISMATCH")
print("arrays compared:", n, " with a class:", nz, " ALL OK" if ok else " FAILED")
