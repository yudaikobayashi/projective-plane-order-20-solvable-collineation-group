# Order 100 with S = Z2^2 and an elation subgroup U of order 5 (Z10xZ10, Z5xD20, Z2xZ50 with tau an elation).
# Quotient by U: Hbar = H/U = Z2 x Z10 (order 20), Omega = its Sylow 2-subgroup (order 4).
# 4 x 4 array of cells T_ij = transversals of Omega in Hbar (5 elements, 4^5 = 1024 cells), with
#   sum_j T_ij^-1 T_i'j = 5 Hbar (i != i'),   = 20 + 5 (Hbar - Omega) (i = i').
# Symmetry: T_ij -> b_j T_ij a_i (Hbar abelian: plain shifts), row/column perms, Aut(Hbar).
import sys, time, itertools
import numpy as np
try:
    import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
except Exception as ex: print("nice failed", ex)
N=20; NCOL=4
E=[(e,f,k) for e in range(2) for f in range(2) for k in range(5)]; ix={x:i for i,x in enumerate(E)}      # Z2 x Z2 x Z5
add=lambda x,y:ix[((E[x][0]+E[y][0])%2,(E[x][1]+E[y][1])%2,(E[x][2]+E[y][2])%5)]
neg=lambda x:ix[(E[x][0],E[x][1],(-E[x][2])%5)]
Om=[ix[(e,f,0)] for e in range(2) for f in range(2)]; reps=[ix[(0,0,k)] for k in range(5)]
cells=[tuple(sorted(add(reps[c],w[c]) for c in range(5))) for w in itertools.product(Om,repeat=5)]
cid={c:i for i,c in enumerate(cells)}; NC=len(cells); assert NC==1024
shift=lambda T,s:tuple(sorted(add(s,t) for t in T))
cls=[-1]*NC; classreps=[]
for i,T in enumerate(cells):
    if cls[i]<0:
        k=len(classreps); classreps.append(i)
        for s in range(N): cls[cid[shift(T,s)]]=k
K=len(classreps)
auts=[]
for m in itertools.product(range(2),repeat=4):
    if (m[0]*m[3]-m[1]*m[2])%2==1:
        for c in range(1,5): auts.append([ix[((m[0]*e+m[1]*f)%2,(m[2]*e+m[3]*f)%2,(c*k)%5)] for (e,f,k) in E])
autcls=[[cls[cid[tuple(sorted(A[t] for t in cells[classreps[k]]))]] for k in range(K)] for A in auts]
SH=6
def pack2(cnt): return (sum(int(c)<<(SH*g) for g,c in enumerate(cnt[:10])), sum(int(c)<<(SH*g) for g,c in enumerate(cnt[10:])))
def diffvec(T,U):
    cnt=[0]*N
    for t in T:
        for u in U: cnt[add(neg(t),u)]+=1
    return cnt
selfcnt=[]
for T in cells:
    c=diffvec(T,T); c[0]-=5; selfcnt.append(c)
selfcnt=np.array(selfcnt,dtype=np.int64)                       # NC x 20
SELFV=np.array([0 if g in Om else 5 for g in range(N)],dtype=np.int64)
FLO,FHI=pack2([5]*N)
print("cell classes",K,"|Aut|",len(auts),flush=True)
rows1=[]; seen=set()
crs=selfcnt[classreps]
for ms in itertools.combinations_with_replacement(range(K),NCOL):
    if not (crs[list(ms)].sum(axis=0)==SELFV).all(): continue
    can=min(tuple(sorted(A[k] for k in ms)) for A in autcls)
    if can in seen: continue
    seen.add(can); rows1.append(ms)
print("row-1 classes",len(rows1),flush=True)
DLO=np.zeros((NC,NC),dtype=np.int64); DHI=np.zeros((NC,NC),dtype=np.int64)
# D[t][u] by shifting: counts of u - t ; build with numpy indicator arithmetic
ind=np.zeros((NC,N),dtype=np.int64)
for i,T in enumerate(cells):
    for t in T: ind[i,t]=1
ADD=np.array([[add(neg(a),b) for b in range(N)] for a in range(N)])
for g in range(N):
    # count of g in U - T = sum_t ind[T][t] * ind[U][t+g]
    perm=np.array([add(t,g) for t in range(N)])
    c=ind@ind[:,perm].T                                         # c[T][U]
    if g<10: DLO+=c<<(SH*g)
    else: DHI+=c<<(SH*(g-10))
assert pack2(diffvec(cells[5],cells[77]))==(int(DLO[5,77]),int(DHI[5,77]))
K1=np.int64(0x9E3779B97F4A7C15-(1<<64))
RS=np.array([[cid[shift(cells[c],a)] for a in range(N)] for c in range(NC)],dtype=np.int64)
def compat_rows(bases):
    """all rows (4 cells) U with sum_j T_j^-1 U_j = 5 Hbar for each base row T in bases, and the own-row condition"""
    with np.errstate(over="ignore"):
        hl=np.zeros(NC*NC,dtype=np.int64); hr=np.zeros(NC*NC,dtype=np.int64); ht=np.int64(0); mult=np.int64(1)
        for b in bases:
            for (Dm,F) in ((DLO,FLO),(DHI,FHI)):
                l=(Dm[b[0]][:,None]+Dm[b[1]][None,:]).ravel(); r=(Dm[b[2]][:,None]+Dm[b[3]][None,:]).ravel()
                hl+=mult*l; hr+=mult*r; ht+=mult*np.int64(F); mult=mult*K1
        need=ht-hl
    order=np.argsort(hr,kind="stable"); hs=hr[order]
    lo=np.searchsorted(hs,need,"left"); hi=np.searchsorted(hs,need,"right"); cnt=hi-lo; nz=np.nonzero(cnt)[0]
    if len(nz)==0: return np.zeros((0,4),dtype=np.int64)
    la=np.repeat(nz,cnt[nz]); pos=np.concatenate([np.arange(lo[a],hi[a]) for a in nz]); ra=order[pos]
    rows=np.stack([la//NC,la%NC,ra//NC,ra%NC],axis=1)
    ok=(selfcnt[rows].sum(axis=1)==SELFV[None,:]).all(axis=1)
    for b in bases: ok&=compat_mask(b,rows)
    return rows[ok]
def compat_mask(r,L):
    lo=np.zeros(len(L),dtype=np.int64); hi=np.zeros(len(L),dtype=np.int64)
    for j in range(NCOL): lo+=DLO[r[j]][L[:,j]]; hi+=DHI[r[j]][L[:,j]]
    return (lo==FLO)&(hi==FHI)
if __name__=="__main__":
    lo_=int(sys.argv[1]) if len(sys.argv)>1 else 0; hi_=int(sys.argv[2]) if len(sys.argv)>2 else len(rows1); step=int(sys.argv[3]) if len(sys.argv)>3 else 1
    t0=time.time(); maxrows=0; found=[]
    for n in range(lo_,min(hi_,len(rows1)),step):
        r1=tuple(classreps[k] for k in rows1[n])
        L=compat_rows([r1]); best=1; n2=n3=n4=0
        if len(L):
            best=2
            key=np.zeros(len(L),dtype=np.int64)
            for j in range(NCOL): key=key*NC+L[:,j]
            mn=key.copy()
            for a_ in range(1,N):
                k2=np.zeros(len(L),dtype=np.int64)
                for j in range(NCOL): k2=k2*NC+RS[L[:,j],a_]
                mn=np.minimum(mn,k2)
            cand2=L[key==mn]; n2=len(cand2)
            for r2 in cand2:
                L2=L[compat_mask(r2,L)]; n3+=len(L2)
                if len(L2)==0: continue
                best=max(best,3)
                for r3 in L2:
                    L3=L2[compat_mask(r3,L2)]; n4+=len(L3)
                    if len(L3):
                        best=4; found.append((r1,tuple(r2),tuple(r3),tuple(L3[0]))); print("FOUR ROWS",found[-1],flush=True)
        maxrows=max(maxrows,best)
        print(n,rows1[n],"rows compatible with row 1:",len(L),"row-2 reps",n2,"(r2,r3)",n3,"(r2,r3,r4)",n4,"max rows",best,"t %.0f"%(time.time()-t0),flush=True)
    print("DONE range",lo_,hi_,step,"max number of mutually compatible rows",maxrows,"four-row solutions",len(found),flush=True)
