import itertools
import numpy as np
S4 = list(itertools.permutations(range(4))); h, B, lam = 5, 4, 5
allf = np.array(list(itertools.product(range(4), repeat=h)), dtype=np.int64)
def classes_f0(row, v0=0):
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
    sel0 = np.nonzero(allf[:, 0] == v0)[0]; alli = np.arange(len(allf))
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
