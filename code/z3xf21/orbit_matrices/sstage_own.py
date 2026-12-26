# audit: own enumeration of the S-level orbit matrices (a0, C, W, A) for n = 20 (S = Z3 x F21, 6 regular orbits)
# equations derived by me from the orbit identity  sum_X b(O,X) a(O',X) = |O'| + n[O=O'] :
#   3 sum C = n - a0, 3 sum C^2 = 2n - a0^2 (same for W); rows: sum_j A_ij = n - C_i, sum A_ij^2 = 4n - 3C_i^2,
#   sum_j A_ij W_j = n - a0 C_i, sum_j A_ij A_kj = 3n - 3 C_i C_k; columns dually.
# canonical form: min over all row perms x column perms of (C, W, A) -> classes.  Compare with orbmat_n20.txt.
import itertools, sys
n=20; R=6
def vecs(a0):
    out=[]
    def rec(k,cur,s,q):
        if k==R:
            if 3*s==n-a0 and 3*q==2*n-a0*a0: out.append(tuple(cur))
            return
        for x in range(0,(cur[-1] if cur else 7)+1):
            if 3*(s+x)>n-a0 or 3*(q+x*x)>2*n-a0*a0: break
            rec(k+1,cur+[x],s+x,q+x*x)
    rec(0,[],0,0); return out
def canon(C,W,A):
    best=None
    for p in itertools.permutations(range(R)):
        Cp=tuple(C[i] for i in p)
        if any(Cp[i]<Cp[i+1] for i in range(R-1)): continue
        Ap=[A[i] for i in p]
        for q in itertools.permutations(range(R)):
            Wq=tuple(W[j] for j in q)
            if any(Wq[j]<Wq[j+1] for j in range(R-1)): continue
            key=(Cp,Wq,tuple(tuple(r[j] for j in q) for r in Ap))
            if best is None or key<best: best=key
    return best
classes=set(); raw=0
for a0 in (2,5):
    for C in vecs(a0):          # nonincreasing
        for W in vecs(a0):
            # row candidates per value of c
            cand={}
            for c in set(C):
                L=[]
                def rec(j,cur,s,q,d):
                    if j==R:
                        if s==n-c and q==4*n-3*c*c and d==n-a0*c: L.append(tuple(cur))
                        return
                    for x in range(0,n+1):
                        if s+x>n-c or q+x*x>4*n-3*c*c or d+x*W[j]>n-a0*c: break
                        rec(j+1,cur+[x],s+x,q+x*x,d+x*W[j])
                rec(0,[],0,0,0); cand[c]=L
            rows=[]
            def dfs(i):
                global raw
                if i==R:
                    A=rows
                    for j in range(R):
                        col=[A[r][j] for r in range(R)]
                        if sum(col)!=n-W[j] or sum(x*x for x in col)!=4*n-3*W[j]**2: return
                        if sum(col[r]*C[r] for r in range(R))!=n-a0*W[j]: return
                        for k in range(j+1,R):
                            if sum(A[r][j]*A[r][k] for r in range(R))!=3*n-3*W[j]*W[k]: return
                    raw+=1; classes.add((a0,)+canon(C,W,[tuple(r) for r in A])); return
                for v in cand[C[i]]:
                    if i>0 and C[i]==C[i-1] and v>rows[-1]: continue      # rows with equal c in nonincreasing order
                    if all(sum(a*b for a,b in zip(v,rows[k]))==3*n-3*C[i]*C[k] for k in range(i)):
                        if any(sum(rows[k][j] for k in range(i))+v[j]>n-W[j] for j in range(R)): continue
                        rows.append(v); dfs(i+1); rows.pop()
            dfs(0)
print('raw (rows sorted within equal c)',raw,'classes',len(classes), {a:sum(1 for c in classes if c[0]==a) for a in (2,5)})
theirs=set(); cnt=0
for line in open('orbmat_n20.txt'):
    p=line.split('|'); idx,a0=map(int,p[0].split()); C=list(map(int,p[1].split())); Wv=list(map(int,p[2].split()))
    A=[tuple(map(int,r.split())) for r in p[3].split('/')]
    theirs.add((a0,)+canon(C,Wv,A)); cnt+=1
print('theirs rows',cnt,'classes',len(theirs),'same set',theirs==classes)
