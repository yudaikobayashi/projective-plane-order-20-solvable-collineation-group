# Independent check of compat_rows (row80.py): for random first rows (cells arbitrary), compare the number of rows U with
# sum_j T_j^-1 U_j = 5S and U_1 in a small set, computed (a) by row80.compat_rows logic without the own-row filter, (b) by plain counting.
import sys, random, itertools
import numpy as np
sys.argv=[sys.argv[0],sys.argv[1]]
import row80 as R
random.seed(1)
def direct(r1,u1set):
    # plain: unpacked count vectors, numpy int8, no packing
    def vec(t,u):
        c=np.zeros(16,dtype=np.int16)
        for a in R.cells[t]:
            for b in R.cells[u]: c[R.MT[R.INV[a]][b]]+=1
        return c
    V=[np.array([vec(r1[j],u) for u in range(256)]) for j in range(5)]
    res=[]
    for u1 in u1set:
        for u2 in range(256):
            a=V[0][u1]+V[1][u2]
            if a.max()>5: continue
            for u3 in range(256):
                b=a+V[2][u3]
                if b.max()>5: continue
                c=b[None,:]+V[3]                      # 256 x 16
                ok=np.nonzero(c.max(axis=1)<=5)[0]
                for u4 in ok:
                    need=5-c[u4]
                    m=np.nonzero((V[4]==need[None,:]).all(axis=1))[0]
                    for u5 in m: res.append((u1,u2,u3,int(u4),int(u5)))
    return sorted(res)
def viaR(r1,u1set):
    saved=R.SELF
    V=[R.D[r1[j]] for j in range(5)]
    # reuse compat_rows but disable own-row filter by monkeypatching selfv to zeros and SELF to 0
    sv=R.selfv; R.selfv=np.zeros(256,dtype=np.uint64); R.SELF=0
    out=[tuple(int(x) for x in r) for r in R.compat_rows(r1) if int(r[0]) in u1set]
    R.selfv=sv; R.SELF=saved
    return sorted(out)
for trial in range(int(sys.argv[2]) if len(sys.argv)>2 else 3):
    pass
tests=[tuple(R.classreps[k] for k in R.rows1[n]) for n in (1,5)]+[tuple(random.randrange(256) for _ in range(5)) for _ in range(2)]
for r1 in tests:
    u1set=set(random.sample(range(256),6))
    a=direct(r1,u1set); b=viaR(r1,u1set)
    print(r1,"direct",len(a),"meet-in-the-middle",len(b),"equal",a==b,flush=True)
