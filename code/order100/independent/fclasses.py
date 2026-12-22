# fclasses.py — recount the numbers of the original decomposition (cells 52, F-row classes 172 / 509) independently,
import psutil; psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
# from my own group tables (g_z20.txt, g_dic5.txt). Only for comparison of counts.
import sys, itertools
from collections import Counter
def load(fn):
    with open(fn) as f:
        N,z,n,lam=map(int,f.readline().split()); M=[list(map(int,f.readline().split())) for _ in range(N)]
    return N,z,M
for fn in ["g_z20.txt","g_dic5.txt"]:
    N,z,M=load(fn); inv=[M[a].index(0) for a in range(N)]
    # cosets of <z>
    cos=[]; seen=set()
    for a in range(N):
        if a in seen: continue
        cos.append((a,M[a][z])); seen|={a,M[a][z]}
    trans=[frozenset(c[(b>>i)&1] for i,c in enumerate(cos)) for b in range(1<<len(cos))]
    # automorphisms (brute force on 2 generators is enough for these groups; use all pairs)
    def gen_closure(gs):
        S={0}; fr=[0]
        while fr:
            x=fr.pop()
            for g in gs:
                y=M[x][g]
                if y not in S: S.add(y); fr.append(y)
        return S
    gens=None
    for a in range(N):
        if len(gen_closure([a]))==N: gens=[a]; break
    if gens is None:
        for a,b in itertools.combinations(range(N),2):
            if len(gen_closure([a,b]))==N: gens=[a,b]; break
    auts=[]
    for imgs in itertools.product(range(N),repeat=len(gens)):
        f={0:0}; fr=[0]; ok=True
        while fr and ok:
            x=fr.pop()
            for g,ig in zip(gens,imgs):
                y=M[x][g]; fy=M[f[x]][ig]
                if y not in f: f[y]=fy; fr.append(y)
                elif f[y]!=fy: ok=False; break
        if ok and len(set(f.values()))==N and all(f[M[a][b]]==M[f[a]][f[b]] for a in range(N) for b in range(N)):
            auts.append(f)
    # cell classes under left shift
    def canon_cell(T): return min(frozenset(M[g][t] for t in T) for g in range(N)) and min(tuple(sorted(M[g][t] for t in T)) for g in range(N))
    cc={}
    for T in trans: cc.setdefault(canon_cell(T),T)
    cells=list(cc.values())
    def auto(T):
        v=[0]*N
        for a in T:
            for b in T: v[M[inv[a]][b]]+=1
        return tuple(v)
    A=[auto(T) for T in cells]
    target=[20 if h in (0,z) else 20 for h in range(N)]; target[0]=40; target[z]=0
    # rows: multisets of 4 cell classes with sum of autocorrelations = target
    rows=[]
    for comb in itertools.combinations_with_replacement(range(len(cells)),4):
        s=[sum(A[c][h] for c in comb) for h in range(N)]
        if s==target: rows.append(comb)
    # classes under Aut (and optionally a common right shift), acting on cell classes
    ccidx={k:i for i,k in enumerate(cc.keys())}
    def cellmap(i,f=None,h=None):
        T=cells[i]
        if f is not None: T=[f[t] for t in T]
        if h is not None: T=[M[t][h] for t in T]
        return ccidx[canon_cell(T)]
    import sys
    perms_aut=[[cellmap(i,f) for i in range(len(cells))] for f in auts]
    perms_r=[[cellmap(i,None,h) for i in range(len(cells))] for h in range(N)]
    print(fn,"cells",len(cells),"rows",len(rows),flush=True)
    def orbits(use_right):
        G=[(pa,pr) for pa in perms_aut for pr in (perms_r if use_right else [list(range(len(cells)))])]
        seenr=set(); cnt=0
        for r in rows:
            if r in seenr: continue
            cnt+=1
            for pa,pr in G: seenr.add(tuple(sorted(pr[pa[i]] for i in r)))
        return cnt
    print(fn, "N",N,"|Aut|",len(auts),"cells",len(cells),"F rows (multisets)",len(rows),"classes Aut only",orbits(False),"Aut+right",orbits(True))
