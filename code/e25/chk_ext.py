# Independent check (Python, numpy; from the definition) of rows 1 and of the classes f found by std1 ext2.
#   python chk_ext.py rowsfile logprefix nsample seed
# For every row 1 in the file: the self conditions (u = 1..4).  For a random sample: all f with f(pos 0) = 0 by a
# different method (block-wise count vectors, numpy sort-merge) -> must equal f0 of the log; f0self likewise.
import sys, itertools, random
import numpy as np
S4 = list(itertools.permutations(range(4)))
h, B, lam = 5, 4, 5
rows = [list(map(int, l.split()))[1:] for l in open(sys.argv[1])]
log = {}
import glob
for fn in glob.glob(sys.argv[2] + "*.log"):
    for l in open(fn):
        if l.startswith("item"):
            p = l.split(); log[int(p[1])] = (int(p[2].split("=")[1]), int(p[3].split("=")[1]), int(p[5].split("=")[1]))
nsample, seed = int(sys.argv[3]), int(sys.argv[4])
def s(row, b, k): return S4[row[b*h + (k % h)]]
bad = 0
for row in rows:
    for u in range(1, h):
        for i in range(4):
            for i2 in range(4):
                if sum(1 for b in range(B) for k in range(h) if s(row, b, k)[i] == s(row, b, k-u)[i2]) != lam: bad += 1
print("rows 1:", len(rows), " self-condition violations:", bad)
rnd = random.Random(seed)
idx = rnd.sample(sorted(log), min(nsample, len(log)))
allf = np.array(list(itertools.product(range(4), repeat=h)), dtype=np.int64)     # 1024 x 5 : values of f on a block
ok = True
for it in idx:
    row = rows[it]
    def words(b):
        lo = np.zeros(len(allf), dtype=np.int64); hi = np.zeros(len(allf), dtype=np.int64)
        for u in range(h):
            for i in range(4):
                c = np.zeros(len(allf), dtype=np.int64)
                for k in range(h): c += (allf[:, k] == s(row, b, k+u)[i])
                f = u*4+i
                if f < 12: lo += c << (5*f)
                else: hi += c << (5*(f-12))
        return lo, hi
    W = [words(b) for b in range(B)]
    sel0 = np.nonzero(allf[:, 0] == 0)[0]            # f(pos 0) = 0 on block 0
    def pairs(b1, b2, sel1):
        lo = (W[b1][0][sel1][:, None] + W[b2][0][None, :]).ravel(); hi = (W[b1][1][sel1][:, None] + W[b2][1][None, :]).ravel()
        ia = np.repeat(sel1, len(allf)); ib = np.tile(np.arange(len(allf)), len(sel1))
        return lo, hi, ia, ib
    lo1, hi1, a1, b1 = pairs(0, 1, sel0)
    lo2, hi2, a2, b2 = pairs(2, 3, np.arange(len(allf)))
    Tlo = sum(lam << (5*f) for f in range(12)); Thi = sum(lam << (5*f) for f in range(8))
    need_lo, need_hi = Tlo - lo1, Thi - hi1
    ol = np.lexsort((need_hi, need_lo)); orr = np.lexsort((hi2, lo2))
    L = np.stack([need_lo[ol], need_hi[ol]], 1); R = np.stack([lo2[orr], hi2[orr]], 1)
    # merge
    fs = []
    Lk = [tuple(x) for x in L.tolist()]; 
    Rset = {}
    for jj, x in enumerate(map(tuple, R.tolist())): Rset.setdefault(x, []).append(jj)
    for ii, x in enumerate(Lk):
        for jj in Rset.get(x, ()):
            f = list(allf[a1[ol[ii]]]) + list(allf[b1[ol[ii]]]) + list(allf[a2[orr[jj]]]) + list(allf[b2[orr[jj]]])
            fs.append(f)
    # verify and self-correlation from the definition
    nself = 0
    for f in fs:
        for u in range(h):
            for i in range(4):
                assert sum(1 for b in range(B) for k in range(h) if s(row, b, k+u)[i] == f[b*h+k]) == lam
        if all(sum(1 for b in range(B) for k in range(h) if f[b*h+k] == f[b*h+(k-u) % h]) == lam for u in range(1, h)): nself += 1
    good = (len(fs), nself) == log[it][:2]
    ok &= good
    print("item", it, "python f0 =", len(fs), "f0self =", nself, "| log", log[it], "OK" if good else "MISMATCH")
print("ALL OK" if ok and bad == 0 else "FAILED")
