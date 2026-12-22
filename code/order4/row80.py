# Order 80, a = 4, S = Z4 x Z4 (abelian), quotient by <tau>: exhaustive search by rows.
# Cells T_ij = transversals of Omega = 2S in S (256 of them).  Conditions (rows):
#   sum_j T_ij^-1 T_i'j = 5 S (i != i'),  sum_j T_ij^-1 T_ij = 20*1 + 5 (S \ Omega).
# Symmetry: T_ij -> b_j T_ij a_i, row perms, column perms, Aut(S).  S = Z4xZ4 or Z4:Z4 (argv[1]).
# Row 1 runs over multisets of 5 cell classes (mod shift, mod Aut(S)); for each, list ALL rows U compatible with it
# (meet in the middle), then look for 4 pairwise compatible rows among them.
import sys, time, itertools
import numpy as np
try:
    import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
except Exception as ex: print("nice failed", ex)
NAME=sys.argv[1]
E=[(a,b) for a in range(4) for b in range(4)]; ix={e:i for i,e in enumerate(E)}
if NAME=="Z4xZ4": mulE=lambda x,y:((x[0]+y[0])%4,(x[1]+y[1])%4)
else: mulE=lambda x,y:((x[0]+(y[0] if x[1]%2==0 else -y[0]))%4,(x[1]+y[1])%4)      # Z4:Z4, (a,b) = x^a y^b, y x y^-1 = x^-1
MT=[[ix[mulE(E[i],E[j])] for j in range(16)] for i in range(16)]
assert all(MT[MT[i][j]][k]==MT[i][MT[j][k]] for i in range(16) for j in range(16) for k in range(16))
add=lambda x,y:MT[x][y]                      # group product x*y
INV=[next(j for j in range(16) if MT[i][j]==0) for i in range(16)]
neg=lambda x:INV[x]
Om=[ix[(0,0)],ix[(2,0)],ix[(0,2)],ix[(2,2)]]; reps=[ix[(0,0)],ix[(1,0)],ix[(0,1)],ix[(1,1)]]
assert all(MT[w][g]==MT[g][w] for w in Om for g in range(16))
cells=[tuple(sorted(add(reps[c],w[c]) for c in range(4))) for w in itertools.product(Om,repeat=4)]
cid={c:i for i,c in enumerate(cells)}; NC=len(cells); assert NC==256
shift=lambda T,s:tuple(sorted(add(s,t) for t in T))      # left shift s*T (change of base line; leaves T^-1 T' unchanged)
cls=[-1]*NC; classreps=[]
for i,T in enumerate(cells):
    if cls[i]<0:
        k=len(classreps); classreps.append(i)
        for s in range(16): cls[cid[shift(T,s)]]=k
K=len(classreps)
# Aut(S): all bijective homomorphisms (brute force on images of the generators x=(1,0), y=(0,1))
auts=[]
gx,gy=ix[(1,0)],ix[(0,1)]
def word(a,b,X,Y):
    r=0
    for _ in range(a): r=MT[r][X]
    for _ in range(b): r=MT[r][Y]
    return r
for X in range(16):
    for Y in range(16):
        A=[word(a,b,X,Y) for (a,b) in E]
        if len(set(A))==16 and all(A[MT[i][j]]==MT[A[i]][A[j]] for i in range(16) for j in range(16)): auts.append(A)
autcls=[[cls[cid[tuple(sorted(A[t] for t in cells[classreps[k]]))]] for k in range(K)] for A in auts]
def pack(cnt): return sum(int(c)<<(4*g) for g,c in enumerate(cnt))
def diffvec(T,U):
    cnt=[0]*16
    for t in T:
        for u in U: cnt[add(neg(t),u)]+=1
    return cnt
selfv=[]
for T in cells:
    c=diffvec(T,T); c[0]-=4; selfv.append(pack(c))
selfv=np.array(selfv,dtype=np.uint64)
SELF=pack([0 if g in Om else 5 for g in range(16)]); FULL=pack([5]*16)
print("cell classes",K,"|Aut|",len(auts),flush=True)
# row-1 classes
rows1=[]; seen=set()
for ms in itertools.combinations_with_replacement(range(K),5):
    if int(sum(int(selfv[classreps[k]]) for k in ms))!=SELF: continue
    can=min(tuple(sorted(A[k] for k in ms)) for A in autcls)
    if can in seen: continue
    seen.add(can); rows1.append(ms)
print("row-1 classes",len(rows1),flush=True)
D=np.array([[pack(diffvec(cells[t],cells[u])) for u in range(NC)] for t in range(NC)],dtype=np.uint64)  # D[t][u] = packed (U - T)
def nibbles_le5(v):
    ok=np.ones(v.shape,dtype=bool)
    for g in range(16): ok&=((v>>np.uint64(4*g))&np.uint64(15))<=np.uint64(5)
    return ok
def compat_rows(r1):
    V=[D[r1[j]] for j in range(5)]
    left=(V[0][:,None]+V[1][None,:]).ravel(); lok=nibbles_le5(left)
    li=np.nonzero(lok)[0]; need=np.uint64(FULL)-left[li]
    r34=(V[2][:,None]+V[3][None,:]).ravel(); ok34=nibbles_le5(r34); i34=np.nonzero(ok34)[0]
    right=(r34[i34][:,None]+V[4][None,:]).ravel()
    order=np.argsort(right,kind="stable"); rs=right[order]
    lo=np.searchsorted(rs,need,"left"); hi=np.searchsorted(rs,need,"right")
    cnt=(hi-lo).astype(np.int64); nz=np.nonzero(cnt)[0]
    if len(nz)==0: return np.zeros((0,5),dtype=np.int64)
    la=np.repeat(li[nz],cnt[nz])                                  # left index for every match
    pos=np.concatenate([np.arange(lo[a_],hi[a_]) for a_ in nz])   # positions in the sorted right array
    o=order[pos]; q=o//NC; u5=o%NC; u34=i34[q]
    rows=np.stack([la//NC,la%NC,u34//NC,u34%NC,u5],axis=1).astype(np.int64)
    sv=selfv[rows].sum(axis=1)
    return rows[sv==np.uint64(SELF)]

RS=np.array([[cid[tuple(sorted(MT[t][a_] for t in cells[c]))] for a_ in range(16)] for c in range(NC)],dtype=np.int64)   # right shift T*a
def compat_mask(r,L): 
    acc=np.zeros(len(L),dtype=np.uint64)
    for j in range(5): acc+=D[r[j]][L[:,j]]
    return acc==np.uint64(FULL)
if __name__=="__main__":
    lo_=int(sys.argv[2]) if len(sys.argv)>2 else 0; hi_=int(sys.argv[3]) if len(sys.argv)>3 else len(rows1)
    t0=time.time(); maxrows=0; found=[]
    for n in range(lo_,min(hi_,len(rows1))):
        r1=tuple(classreps[k] for k in rows1[n])
        L=compat_rows(r1); best=1; n2=n3=n4=n5=0
        if len(L):
            best=2
            # row 2 up to right shift: keep rows that are lexicographically minimal in their right-shift orbit
            key=np.zeros(len(L),dtype=np.int64)
            for j in range(5): key=key*NC+L[:,j]
            mn=key.copy()
            for a_ in range(1,16):
                k2=np.zeros(len(L),dtype=np.int64)
                for j in range(5): k2=k2*NC+RS[L[:,j],a_]
                mn=np.minimum(mn,k2)
            cand2=L[key==mn]; n2=len(cand2)
            for r2 in cand2:
                L2=L[compat_mask(r2,L)]; n3+=len(L2)
                if len(L2)==0: continue
                best=max(best,3)
                for r3 in L2:
                    L3=L2[compat_mask(r3,L2)]; n4+=len(L3)
                    if len(L3)==0: continue
                    best=max(best,4)
                    for r4 in L3:
                        L4=L3[compat_mask(r4,L3)]; n5+=len(L4)
                        if len(L4):
                            best=5; found.append((r1,tuple(r2),tuple(r3),tuple(r4),tuple(L4[0])))
                            print("FIVE ROWS",found[-1],flush=True)
        maxrows=max(maxrows,best)
        print(n,rows1[n],"rows compatible with row 1:",len(L),"row-2 reps",n2,"(r2,r3) pairs",n3,"(r2,r3,r4)",n4,"(r2..r5)",n5,"max rows",best,"t %.0f"%(time.time()-t0),flush=True)
    print("DONE range",lo_,hi_,"max number of mutually compatible rows",maxrows,"five-row solutions",len(found),flush=True)
