# stage 1: 4x4 arrays of subsets S_ab of Z5, u=2S-G, sum_b corr(u_ab,u_a''b)=20*delta (Hadamard matrix of order 20 with free Z5)
import itertools, sys
def uvec(m): return [1 if m>>i&1 else -1 for i in range(5)]
U=[uvec(m) for m in range(32)]
def corr(m1,m2):
    a,b=U[m1],U[m2]
    return tuple(sum(a[i]*b[(i+d)%5] for i in range(5)) for d in range(5))
C=[[corr(a,b) for b in range(32)] for a in range(32)]
def add(x,y): return tuple(p+q for p,q in zip(x,y))
rows=[]
for r in itertools.product(range(1,31),repeat=4):
    s=(0,)*5
    for m in r: s=add(s,C[m][m])
    if s==(20,0,0,0,0): rows.append(r)
print("rows",len(rows))
def orth(r1,r2):
    s=(0,)*5
    for a,b in zip(r1,r2): s=add(s,C[a][b])
    return s==(0,)*5
r1=(1,1,3,5)
assert r1 in rows
def shift(m,t): return ((m<<t)|(m>>(5-t)))&31
def rownorm(r):  # translation and complement of a row
    best=None
    for t in range(5):
        x=tuple(shift(m,t) for m in r)
        for y in (x,tuple(31^m for m in x)):
            if best is None or y<best: best=y
    return best
cand=sorted(set(rownorm(r) for r in rows if orth(r1,r)))
print("rows orthogonal to r1 (mod translation, complement)",len(cand))
sols=[]
for i,a in enumerate(cand):
    for j in range(i+1,len(cand)):
        b=cand[j]
        if not orth(a,b): continue
        for k in range(j+1,len(cand)):
            c=cand[k]
            if orth(a,c) and orth(b,c): sols.append((r1,a,b,c))
print("arrays (row1 fixed, rows 2-4 unordered)",len(sols))
# canonical form under: row perms, col perms, row/col translations, row/col complements, Aut(Z5)
def mul(m,k): 
    r=0
    for i in range(5):
        if m>>i&1: r|=1<<(i*k%5)
    return r
def colnorm(M):
    # normalise each column by translation+complement using lexicographic min of column tuple, then sort columns
    cols=[]
    for j in range(4):
        col=tuple(M[i][j] for i in range(4))
        cols.append(rownorm(col))
    cols.sort()
    return tuple(tuple(cols[j][i] for j in range(4)) for i in range(4))
def canon(M):
    best=None
    for k in (1,2,3,4):
        Mk=[[mul(m,k) for m in r] for r in M]
        for p in itertools.permutations(range(4)):
            Mp=[Mk[i] for i in p]
            # row translations/complements: 10^4 combos; reduce: normalise rows so that column 0 ... brute force over row ops
            for ops in itertools.product(range(10),repeat=4):
                Mo=[[ (shift(m,o%5))^(31 if o>=5 else 0) for m in r] for r,o in zip(Mp,ops)]
                c=colnorm(Mo)
                if best is None or c<best: best=c
    return best
if '--canon' in sys.argv:
    cl={}
    for n,M in enumerate(sols):
        c=canon(M); cl.setdefault(c,[]).append(n)
    print("classes",len(cl))
    with open("st1_classes.txt","w") as f:
        for c in sorted(cl): f.write(" ".join(str(m) for r in c for m in r)+"  # %d\n"%len(cl[c]))
with open("st1_all.txt","w") as f:
    for M in sols: f.write(" ".join(str(m) for r in M for m in r)+"\n")
