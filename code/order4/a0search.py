# Order 80, a = 0: 5 x 5 array D_ij of subsets of Q (|Q| = 20), rows are partitions of Q with sum_j D_ij^-1 D_ij = 16 + 4Q
# (listed by rows_a0.exe), and for i != i':  sum_j D_ij^-1 D_i'j = 4Q - 4  (in particular D_ij, D_i'j disjoint).
# Symmetry: D_ij -> b D_ij a (global a, b in Q), Aut(Q), row perms, column perms.
# Row 1 runs over orbit representatives of the row objects; rows 2.. are taken from the full list with all 120 column orders.
import sys, time, itertools
import numpy as np
try:
    import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
except Exception as ex: print("nice failed", ex)
NAME=sys.argv[1]; dih = NAME=="D20"; N=20
def mul(i,j):
    e,k=divmod(i,10); f,m=divmod(j,10)
    kk=(k+((10-m) if (dih and e) else m))%10
    return ((e+f)%2)*10+kk
MT=[[mul(i,j) for j in range(N)] for i in range(N)]
INV=[MT[i].index(0) for i in range(N)]
assert all(MT[MT[i][j]][k]==MT[i][MT[j][k]] for i in range(N) for j in range(N) for k in range(N))
rows=[tuple(sorted(int(x) for x in l.split())) for l in open("rows_a0_%s.txt"%NAME.lower()) if len(l.split())==5]
R=len(rows); idx={r:i for i,r in enumerate(rows)}
print(NAME,"row objects (unordered partitions)",R,flush=True)
def bits(m): return [q for q in range(N) if m>>q&1]
def selfok(r):
    cnt=[0]*N
    for m in r:
        b=bits(m)
        for d in b:
            for d2 in b: cnt[MT[INV[d]][d2]]+=1
    return cnt[0]==20 and all(c==4 for c in cnt[1:])
assert all(selfok(r) for r in rows[:200])
def img(r,perm): return tuple(sorted(sum(1<<perm[q] for q in bits(m)) for m in r))
# generators of the symmetry group acting on Q as permutations
gens=[[MT[1][q] for q in range(N)],[MT[10][q] for q in range(N)],[MT[q][1] for q in range(N)],[MT[q][10] for q in range(N)]]
def word(k,e,X,Y):
    r=0
    for _ in range(k): r=MT[r][X]
    for _ in range(e): r=MT[r][Y]
    return r
auts=[]
for X in range(N):
    for Y in range(N):
        A=[word(q%10,q//10,X,Y) for q in range(N)]
        if len(set(A))==N and all(A[MT[i][j]]==MT[A[i]][A[j]] for i in range(N) for j in range(N)): auts.append(A)
print("|Aut Q|",len(auts),flush=True)
gens+=auts
par=list(range(R))
def find(a):
    while par[a]!=a: par[a]=par[par[a]]; a=par[a]
    return a
for g in gens:
    for i,r in enumerate(rows):
        j=idx[img(r,g)]                      # KeyError here would mean the list is not closed (bug)
        a,b=find(i),find(j)
        if a!=b: par[max(a,b)]=min(a,b)
reps=sorted(set(find(i) for i in range(R)))
print("orbits of row objects",len(reps),flush=True)
M=np.array(rows,dtype=np.int64)                               # R x 5 masks
perms=list(itertools.permutations(range(5)))
SH=6
def Wtab(D):                                                   # W[q] = packed counts of { d^-1 q : d in D }, two words (g < 10, g >= 10)
    lo=np.zeros(N,dtype=np.int64); hi=np.zeros(N,dtype=np.int64)
    for q in range(N):
        for d in bits(D):
            g=MT[INV[d]][q]
            if g<10: lo[q]+=1<<(SH*g)
            else: hi[q]+=1<<(SH*(g-10))
    return lo,hi
TLO=sum(4<<(SH*g) for g in range(1,10)); THI=sum(4<<(SH*g) for g in range(10))
def compat(base,C):
    """base: 5 masks (ordered row); C: n x 5 array of ordered rows.  Boolean mask of rows compatible with base."""
    n=len(C); ok=np.ones(n,dtype=bool)
    for j in range(5): ok&=(C[:,j]&base[j])==0
    lo=np.zeros(n,dtype=np.int64); hi=np.zeros(n,dtype=np.int64)
    for j in range(5):
        wl,wh=Wtab(int(base[j])); col=C[:,j]
        for q in range(N):
            b=(col>>q)&1
            lo+=b*wl[q]; hi+=b*wh[q]
    return ok&(lo==TLO)&(hi==THI)
def ordered_candidates(base):
    out=[]
    for p in perms:
        ok=np.ones(R,dtype=bool)
        for j in range(5): ok&=(M[:,p[j]]&base[j])==0
        if ok.any(): out.append(M[ok][:,list(p)])
    return np.concatenate(out) if out else np.zeros((0,5),dtype=np.int64)
if __name__=="__main__":
    lo_=int(sys.argv[2]) if len(sys.argv)>2 else 0; hi_=int(sys.argv[3]) if len(sys.argv)>3 else len(reps)
    t0=time.time(); maxrows=0; sols=[]
    for n in range(lo_,min(hi_,len(reps))):
        r1=np.array(rows[reps[n]],dtype=np.int64)
        C=ordered_candidates(r1); L=C[compat(r1,C)]; best=1; n3=n4=n5=0
        if len(L):
            best=2
            for a in range(len(L)):
                La=L[a+1:]; L2=La[compat(L[a],La)]; n3+=len(L2)
                if len(L2)==0: continue
                best=max(best,3)
                for b in range(len(L2)):
                    Lb=L2[b+1:]; L3=Lb[compat(L2[b],Lb)]; n4+=len(L3)
                    if len(L3)==0: continue
                    best=max(best,4)
                    for c in range(len(L3)):
                        Lc=L3[c+1:]; L4=Lc[compat(L3[c],Lc)]; n5+=len(L4)
                        if len(L4):
                            best=5; sols.append((tuple(r1),tuple(L[a]),tuple(L2[b]),tuple(L3[c]),tuple(L4[0]))); print("FIVE ROWS",sols[-1],flush=True)
        maxrows=max(maxrows,best)
        print(n,"row 1",tuple(int(x) for x in r1),"sizes",sorted(bin(int(m)).count("1") for m in r1),"disjoint candidates",len(C),"rows compatible with row 1",len(L),
              "{r2,r3}",n3,"{r2,r3,r4}",n4,"{r2..r5}",n5,"max rows",best,"t %.0f"%(time.time()-t0),flush=True)
    print("DONE",NAME,"range",lo_,hi_,"max number of mutually compatible rows",maxrows,"five-row solutions",len(sols),flush=True)
