# Independent checks written for the audit (no code shared with the repo programs).
import itertools, collections, sys
import numpy as np

# ---- 1. Proposition 40a, last step: exhaustive ----
def comps(n, k):
    if k == 1: yield (n,); return
    for a in range(n+1):
        for r in comps(n-a, k-1): yield (a,)+r
C = list(comps(5,5)); sol = 0
for p in C:
    sp = sum(x*x for x in p)
    for q in C:
        if sp + sum(x*x for x in q) == 26 and sum(a*b for a,b in zip(p,q)) == 5: sol += 1
print("40a: compositions", len(C), "solutions of (sum p^2+q^2=26, sum pq=5):", sol)

# ---- 2. a_tau = 0: set partitions of K with self-condition, rows = pairs with sum exactly 4 ----
def d10(a,b):
    r,f,r2,f2 = a%5,a//5,b%5,b//5
    return (r+(r2 if f==0 else -r2))%5 + 5*((f+f2)%2)
def z10(a,b): return (a+b)%10
def rgs(n, q):
    cur=[0]*n
    def rec(d,mx):
        if d==n: yield tuple(cur); return
        for x in range(min(mx+1,q)):
            cur[d]=x
            yield from rec(d+1, max(mx,x+1))
    yield from rec(1,1)
for name,mul in (("D10",d10),("Z10",z10)):
    cnt=collections.Counter(); lab=collections.Counter(); npart=0
    for p in rgs(10,5):
        v=tuple(sum(1 for k in range(10) if p[k]==p[mul(u,k)]) for u in range(1,10))   # |D ∩ uD| summed over blocks
        if max(v)<=4:
            npart+=1; cnt[v]+=1
            nb=max(p)+1; f=1
            for t in range(nb): f*=5-t
            lab[v]+=f
    rows=0; labeled=0
    for v,n in cnt.items():
        w=tuple(4-x for x in v)
        if w in cnt: rows+=n*cnt[w]; labeled+=lab[v]*lab[w]
    print(name,"partitions with self<=4:",npart,"rows (pairs, sum = 4):",rows,"labelled rows:",labeled)

# ---- 3. a_tau = 4 (40c): rows of transversals compatible with row 1, counted in the group ring ----
# S = Z4 x Z2, element (x,y) -> x + 4y ; Omega = {x even}
def mS(g,h): return ((g%4+h%4)%4) + 4*((g//4+h//4)%2)
def iS(g): return ((-(g%4))%4) + 4*(g//4)
OM=[0,2,4,6]
cells=[(w, mS(1,w2)) for w in OM for w2 in OM]
def prod(c,d):
    v=[0]*8
    for x in c:
        for y in d: v[mS(iS(x),y)]+=1
    return v
def count_rows(m, lam):
    # m columns, lam = m/2 ; row 1 = lam x {1,a}, lam x {1,ab}
    row1=[(0,1)]*lam+[(0,5)]*lam
    half=m//2
    def table(cols):
        keys=np.zeros(1,dtype=np.int64)
        for j in cols:
            add=[]
            for c in cells:
                cr=prod(row1[j],c); se=prod(c,c)
                k=0
                for g in range(8): k=k*16+cr[g]
                for g in range(1,8): k=k*16+se[g]
                add.append(k)
            keys=(keys[:,None]+np.array(add,dtype=np.int64)[None,:]).ravel()
        return keys
    A=table(range(half)); B=table(range(half,m))
    tgt=0
    for g in range(8): tgt=tgt*16+lam
    for g in range(1,8): tgt=tgt*16+(lam if g%2 else 0)
    ua,ca=np.unique(A,return_counts=True); ub,cb=np.unique(B,return_counts=True)
    need=tgt-ua
    idx=np.searchsorted(ub,need); idx[idx>=len(ub)]=0
    ok=ub[idx]==need
    return int((ca[ok]*cb[idx[ok]]).sum())
# 4-bit fields: partial sums stay <= 2*5 = 10 per half and the total is compared exactly; no carries since each field <= 10 < 16 in each half
for m in (8,10):
    t=count_rows(m,m//2)
    print("40c m=%d: rows compatible with row 1: %d  (/8 = %s)"%(m,t,t/8))
