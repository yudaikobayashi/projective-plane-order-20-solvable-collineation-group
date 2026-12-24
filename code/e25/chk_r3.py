# Independent check (Python, from the definition) of the two-row arrays and of "no class of a third row".
#   python chk_r3.py tworows.rows
# For each line (rows 1, 2): (1) all conditions (E) inside and between the two rows; (2) every class function f
# (20 positions -> 4 values, f(pos 0) = 0) that agrees 5 times with each of the 20 classes of row 1 (block-wise
# count vectors, dictionary join) and then (3) those that also agree 5 times with each of the 20 classes of row 2.
import sys, itertools
import numpy as np
S4 = list(itertools.permutations(range(4))); h, B, lam = 5, 4, 5
allf = np.array(list(itertools.product(range(4), repeat=h)), dtype=np.int64)
def classes_f0(row):
    s = lambda b, k: S4[row[b*h + (k % h)]]
    def words(b):
        lo = np.zeros(len(allf), dtype=np.int64); hi = np.zeros(len(allf), dtype=np.int64)
        for u in range(h):
            for i in range(4):
                c = np.zeros(len(allf), dtype=np.int64)
                for k in range(h): c += (allf[:, k] == s(b, k+u)[i])
                f = u*4+i
                if f < 12: lo += c << (5*f)
                else: hi += c << (5*(f-12))
        return lo, hi
    W = [words(b) for b in range(B)]
    sel0 = np.nonzero(allf[:, 0] == 0)[0]; alli = np.arange(len(allf))
    Tlo = sum(lam << (5*f) for f in range(12)); Thi = sum(lam << (5*f) for f in range(8))
    lo1 = Tlo - (W[0][0][sel0][:, None] + W[1][0][None, :]).ravel(); hi1 = Thi - (W[0][1][sel0][:, None] + W[1][1][None, :]).ravel()
    lo2 = (W[2][0][:, None] + W[3][0][None, :]).ravel(); hi2 = (W[2][1][:, None] + W[3][1][None, :]).ravel()
    d = {}
    for jj, x in enumerate(zip(lo2.tolist(), hi2.tolist())): d.setdefault(x, []).append(jj)
    fs = []
    n = len(allf)
    for ii, x in enumerate(zip(lo1.tolist(), hi1.tolist())):
        for jj in d.get(x, ()):
            fs.append(list(allf[sel0[ii // n]]) + list(allf[ii % n]) + list(allf[jj // n]) + list(allf[jj % n]))
    return fs
def agree_ok(row, f):
    s = lambda b, k: S4[row[b*h + (k % h)]]
    return all(sum(1 for b in range(B) for k in range(h) if s(b, k+u)[i] == f[b*h+k]) == lam for u in range(h) for i in range(4))
def condE(r1, r2, same):
    bad = 0
    for u in range(h):
        if same and u == 0: continue
        for i in range(4):
            for i2 in range(4):
                if sum(1 for b in range(B) for k in range(h) if S4[r1[b*h+k]][i] == S4[r2[b*h+(k-u) % h]][i2]) != lam: bad += 1
    return bad
tot = [0, 0, 0, 0]
for ln in open(sys.argv[1]):
    v = list(map(int, ln.split())); assert v[0] == 2
    r1, r2 = v[1:21], v[21:41]
    bad = condE(r1, r1, True) + condE(r2, r2, True) + condE(r1, r2, False)
    fs = classes_f0(r1); assert all(agree_ok(r1, f) for f in fs)
    f3 = [f for f in fs if agree_ok(r2, f)]
    tot[0] += 1; tot[1] += bad; tot[2] += len(fs); tot[3] += len(f3)
print("two-row arrays:", tot[0], " violations of (E):", tot[1], " classes compatible with row 1 (f(0)=0):", tot[2], " also with row 2:", tot[3])
