# Find a GH(12; EA(4)) by depth-first search (entries 0..3, group operation XOR), save it, and
# check the invariants of the note gh20-ea4.md on it.
import numpy as np, itertools, sys, time, json
n=12; m=n//4; rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
# all balanced vectors with first entry 0
def balanced():
    out=[]
    pos=list(range(1,n))
    for z in itertools.combinations(pos,m-1):
        r1=[x for x in pos if x not in z]
        for a in itertools.combinations(r1,m):
            r2=[x for x in r1 if x not in a]
            for b in itertools.combinations(r2,m):
                v=[3]*n; v[0]=0
                for x in z: v[x]=0
                for x in a: v[x]=1
                for x in b: v[x]=2
                out.append(v)
    return np.array(out,dtype=np.int8)
C=balanced(); print("balanced vectors:",len(C)); sys.stdout.flush()
def compat(c,r):
    x=c^r
    return ((x==1).sum(1)==m)&((x==2).sum(1)==m)&((x==3).sum(1)==m)
r1=np.array([0]*m+[1]*m+[2]*m+[3]*m,dtype=np.int8)
start=time.time(); best=0; sol=None; nodes=0
def dfs(rows,cand):
    global best,sol,nodes
    nodes+=1
    if len(rows)>best: best=len(rows); print(" rows",best+1,"cands",len(cand),"t=%.0f"%(time.time()-start)); sys.stdout.flush()
    if len(rows)==n-1: sol=[r.copy() for r in rows]; return True
    if len(cand)<n-1-len(rows) or time.time()-start>240: return False
    order=rng.permutation(len(cand))[:6]
    for k in order:
        r=cand[k]; c2=cand[compat(cand,r)]
        if dfs(rows+[r],c2): return True
    return False
dfs([r1],C[compat(C,r1)])
if sol is None: print("no solution found in time; best rows",best+1); sys.exit()
M=np.vstack([np.zeros(n,dtype=np.int8)]+sol); json.dump(M.tolist(),open("gh12.json","w"))
print(M)
# checks
ch=[lambda q:1-2*(q&1), lambda q:1-2*(q>>1), lambda q:(1-2*(q&1))*(1-2*(q>>1))]
H=[np.array(c(M),dtype=np.int64) for c in ch]
print("three Hadamard:",[bool((h@h.T==n*np.eye(n)).all()) for h in H],"col-GH (transpose):",[bool((h.T@h==n*np.eye(n)).all()) for h in H])
W=(H[0]@H[1].T)//4; print("W=H1 H2^T/4 integer:",bool((4*W==H[0]@H[1].T).all()),"W W^T = m^2 I:",bool((W@W.T==m*m*np.eye(n)).all()))
p=W[1:,1:]; A=p%2
print("p zero diagonal:",bool((np.diag(p)==0).all()),"row sums:",set(p.sum(1).tolist()),"col sums:",set(p.sum(0).tolist()))
print("tournament (A+A^T=J-I):",bool(((A+A.T)==1-np.eye(n-1)).all()),"A A^T = I mod 2:",bool(((A@A.T)%2==np.eye(n-1)).all()))
W13=(H[0]@H[2].T)//4; W23=(H[1]@H[2].T)//4
print("W12 W23 = m W13:",bool((W@W23==m*W13).all()), "A13 = A12^T:",bool(((W13[1:,1:]%2)==A.T).all()),"A23 = A12:",bool(((W23[1:,1:]%2)==A).all()))
print("rows of p (sorted abs values):",sorted({tuple(sorted(map(abs,r),reverse=True)) for r in p.tolist()}))
