# Order 100, S = Z4 = <s>, U an elation subgroup of order 5.  Hbar = H/U of order 20 (Z20 or Dic5), Om = image of <s^2> (order 2).
# Point orbits 1,2 (on the lines of pencil-orbit A) and 3,4 (pencil-orbit B); T_ij partial transversals of Om, T_1j + T_2j and T_3j + T_4j full transversals.
#   sum_j T_ij^-1 T_i'j = 20 + 5(Hbar - Om) (i = i'),  5(Hbar - Om) ({i,i'} = {1,2} or {3,4}),  5 Hbar (otherwise).
# Put F = T_1 + T_2, G = T_1 - T_2, F' = T_3 + T_4, G' = T_3 - T_4 (rows of 4 cells).  Then
#   F^-1 F = 40 + 20(Hbar - Om),  F^-1 G = 0,  G^-1 G = 40,  F^-1 F' = 20 Hbar,  F^-1 G' = G^-1 F' = G^-1 G' = 0   (sums over the 4 columns).
# Stage 1: rows F up to symmetry (left shifts per column, Aut).  Stage 2: signings G of F with F^-1 G = 0 and G^-1 G = 40.
import sys, time, itertools
import numpy as np
try:
    import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
except Exception as ex: print("nice failed", ex)
NAME=sys.argv[1]; N=20
if NAME=="Z20":
    MT=[[(i+j)%20 for j in range(N)] for i in range(N)]; OM=[0,10]
else:                                   # Dic5: element a^k b^e = 2k+e? use index k + 10 e ; b a b^-1 = a^-1, b^2 = a^5
    def mul(i,j):
        k,e=i%10,i//10; m,f=j%10,j//10
        kk=(k+(m if e==0 else -m))%10; ee=e+f
        if ee==2: kk=(kk+5)%10; ee=0
        return kk+10*ee
    MT=[[mul(i,j) for j in range(N)] for i in range(N)]; OM=[0,5]
assert all(MT[MT[i][j]][k]==MT[i][MT[j][k]] for i in range(N) for j in range(N) for k in range(N))
INV=[MT[i].index(0) for i in range(N)]
assert all(MT[w][g]==MT[g][w] for w in OM for g in range(N))
cos=[]; seen=set()
for g in range(N):
    if g not in seen:
        c=sorted(MT[g][w] for w in OM); cos.append(c); seen.update(c)
assert len(cos)==10
cells=[tuple(sorted(cos[c][(m>>c)&1] for c in range(10))) for m in range(1024)]; cid={c:i for i,c in enumerate(cells)}
IND=np.zeros((1024,N),dtype=np.int64)
for i,T in enumerate(cells):
    for t in T: IND[i,t]=1
MTn=np.array(MT)
rng=np.random.default_rng(12345)
R1=rng.integers(-2**62,2**62,size=N,dtype=np.int64); R2=rng.integers(-2**62,2**62,size=N,dtype=np.int64); R3=rng.integers(-2**62,2**62,size=N,dtype=np.int64)
def lmul_vec(T,V):
    """V: (n,20) group-ring elements.  Returns T^-1 V: coefficient at g = sum_{t in T} V[t g]."""
    out=np.zeros_like(V)
    for t in T: out+=V[:,MTn[t]]
    return out
def selfprod(V):
    """V^-1 V: coefficient at g = sum_u V[u] V[u g]"""
    out=np.zeros_like(V)
    for u in range(N): out+=V[:,[u]]*V[:,MTn[u]]
    return out
SELF=selfprod(IND)                                     # (1024,20): F_j^-1 F_j for each cell
TS=np.array([40 if g==0 else (0 if g in OM else 20) for g in range(N)],dtype=np.int64)       # 40 + 20(Hbar - Om)
# classes of cells under left shift
shift=lambda T,s:tuple(sorted(MT[s][t] for t in T))
cls=[-1]*1024; classreps=[]
for i,T in enumerate(cells):
    if cls[i]<0:
        k=len(classreps); classreps.append(i)
        for s in range(N): cls[cid[shift(T,s)]]=k
K=len(classreps)
def word(seq,X,Y):
    r=0
    for ch in seq: r=MT[r][X if ch=="x" else Y]
    return r
# automorphisms (brute force over all maps determined by images of generators)
if NAME=="Z20": auts=[[ (c*g)%20 for g in range(N)] for c in (1,3,7,9,11,13,17,19)]
else:
    auts=[]
    for X in range(N):
        for Y in range(N):
            A=[word("x"*(g%10)+"y"*(g//10),X,Y) for g in range(N)]
            if len(set(A))==N and all(A[MT[i][j]]==MT[A[i]][A[j]] for i in range(N) for j in range(N)): auts.append(A)
autcls=[[cls[cid[tuple(sorted(A[t] for t in cells[classreps[k]]))]] for k in range(K)] for A in auts]
Frows=[]; seenc=set()
crs=SELF[classreps]
for ms in itertools.combinations_with_replacement(range(K),4):
    if not (crs[list(ms)].sum(axis=0)==TS).all(): continue
    can=min(tuple(sorted(A[k] for k in ms)) for A in autcls)
    if can in seenc: continue
    seenc.add(can); Frows.append(tuple(classreps[k] for k in ms))
print(NAME,"cell classes",K,"|Aut|",len(auts),"F rows up to symmetry",len(Frows),flush=True)
SG=np.array([[1-2*((m>>c)&1) for c in range(10)] for m in range(1024)],dtype=np.int64)            # signs of the 10 elements (in sorted order of the cell)
def signings(cell):
    V=np.zeros((1024,N),dtype=np.int64)
    for c,t in enumerate(cells[cell]): V[:,t]=SG[:,c]
    return V
def Glist(F,extra=()):
    """all signings G of the row F (4 cells) with F^-1 G = 0, G^-1 G = 40, and X^-1 G = 0 for each row X in extra.  Returns (n,4) signing indices."""
    hs=[]; 
    with np.errstate(over="ignore"):
        for j in range(4):
            V=signings(F[j])
            h=lmul_vec(cells[F[j]],V)@R1+selfprod(V)@R2
            for x,X in enumerate(extra): h=h+lmul_vec(cells[X[j]],V)@np.roll(R3,x)
            hs.append(h)
        left=(hs[0][:,None]+hs[1][None,:]).ravel(); right=(hs[2][:,None]+hs[3][None,:]).ravel()
        need=np.int64(40)*R2[0]-left
    order=np.argsort(right,kind="stable"); rs=right[order]
    lo=np.searchsorted(rs,need,"left"); hi=np.searchsorted(rs,need,"right"); cnt=hi-lo; nz=np.nonzero(cnt)[0]
    if len(nz)==0: return np.zeros((0,4),dtype=np.int64)
    la=np.repeat(nz,cnt[nz]); pos=np.concatenate([np.arange(lo[a],hi[a]) for a in nz]); ra=order[pos]
    rows=np.stack([la//1024,la%1024,ra//1024,ra%1024],axis=1)
    # exact verification
    a=np.zeros((len(rows),N),dtype=np.int64); b=np.zeros((len(rows),N),dtype=np.int64); ex=[np.zeros((len(rows),N),dtype=np.int64) for _ in extra]
    for j in range(4):
        V=signings(F[j]); a+=lmul_vec(cells[F[j]],V)[rows[:,j]]; b+=selfprod(V)[rows[:,j]]
        for x,X in enumerate(extra): ex[x]+=lmul_vec(cells[X[j]],V)[rows[:,j]]
    ok=(a==0).all(axis=1)&(b[:,1:]==0).all(axis=1)&(b[:,0]==40)
    for e in ex: ok&=(e==0).all(axis=1)
    return rows[ok]
if __name__=="__main__":
    t0=time.time(); good=[]
    for n,F in enumerate(Frows):
        L=Glist(F)
        sizes=set()
        for r in L[:2000]:
            sizes.add(tuple(int((SG[r[j]]==1).sum()) for j in range(4)))
        print(n,F,"signings G:",len(L),"sizes of T_1j seen:",sorted(sizes)[:6],"t %.0f"%(time.time()-t0),flush=True)
        if len(L): good.append(n)
    print("DONE",NAME,"F rows with a signing:",len(good),"of",len(Frows),good,flush=True)
