# sizes_ind.py — independent recomputation of the fat-row size equation (different method: 12 columns at once, then partition)
# For each D_00 state: A_00 (4x4).  Find multisets of 12 column vectors c (entries 0..4, sum 5) with
#   sum c c^T = 20I+20J - A00 A00^T,   then count partitions into 3 unordered blocks of 4 columns, each block with row sums (5,5,5,5).
import itertools, sys, collections
perms=list(itertools.permutations(range(4)))
comps=[c for c in itertools.product(range(5),repeat=4) if sum(c)==5]
nC=len(comps)
outer=[[c[r]*c[q] for r in range(4) for q in range(4)] for c in comps]
def solve(T):
    res=[]
    rem=list(T); rs=[15]*4
    chosen=[]
    def dfs(i,k):
        if k==0:
            if not any(rem) : res.append(tuple(chosen))
            return
        if i==nC: return
        # bounds: row sums and squares
        for r in range(4):
            q=rem[5*r]; s=rs[r]
            if q<0 or s<0: return
            if s*s>q*k: return          # Cauchy
            if q>4*s: return            # entries <= 4
        if min(rem)<0: return
        # option: skip comps[i]
        dfs(i+1,k)
        # option: take comps[i] (stay at i for multiset)
        c=comps[i]; o=outer[i]
        for j in range(16): rem[j]-=o[j]
        for r in range(4): rs[r]-=c[r]
        if min(rem)>=0 and min(rs)>=0:
            chosen.append(i); dfs(i,k-1); chosen.pop()
        for j in range(16): rem[j]+=o[j]
        for r in range(4): rs[r]+=c[r]
    dfs(0,12)
    return res
def partitions(ms):
    # number of ways to split the multiset (sorted tuple of 12 comp indices) into an unordered triple of blocks (multisets of 4 with row sums 5)
    found=set()
    ms=list(ms)
    def ok(b): return all(sum(comps[i][r] for i in b)==5 for r in range(4))
    for b1 in set(itertools.combinations(range(12),4)):
        B1=tuple(ms[i] for i in b1)
        if not ok(B1): continue
        rest=[i for i in range(12) if i not in b1]
        for b2 in itertools.combinations(rest,4):
            B2=tuple(ms[i] for i in b2)
            if not ok(B2): continue
            B3=tuple(ms[i] for i in rest if i not in b2)
            if not ok(B3): continue
            found.add(tuple(sorted([B1,B2,B3])))
    return len(found)
for l in open('states26.txt'):
    pi=tuple(map(int,l.split()[:4]))
    A=[[0]*4 for _ in range(4)]
    for s in range(5):
        for e in range(4): A[e][perms[([0]+list(pi))[s]][e]]+=1
    for tr in (0,1):
        B=A if tr==0 else [[A[j][i] for j in range(4)] for i in range(4)]
        T=[(40 if r==q else 20)-sum(B[r][j]*B[q][j] for j in range(4)) for r in range(4) for q in range(4)]
        ms=solve(T)
        n=sum(partitions(m) for m in ms)
        print(pi,'rows' if tr==0 else 'cols','multisets',len(ms),'size triples',n,flush=True)
