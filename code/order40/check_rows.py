# Independent count of the rows (one level) of the stage-1 model for (Z4xZ4):Z3, written from LOG.md sec.2,
# with A4 as the affine maps x -> w^k x + v on F4 (not the permutation encoding of a4std.cpp).
# Expected: 5,458,492,800 rows (ordered columns in block 1).
import itertools, collections, sys
sys.setrecursionlimit(10000)
# F4 = {0,1,w,w2} as 0,1,2,3 ; addition = xor ; multiplication:
def fmul(a,b):
    if a==0 or b==0: return 0
    return ((a-1)+(b-1))%3+1
W=[1,2,3]
els=[(k,v) for k in range(3) for v in range(4)]          # x -> W[k]*x + v
def ap(g,x): return fmul(W[g[0]],x)^g[1]
def mul(g,h):                                             # (g h)(x) = g(h(x))
    return ((g[0]+h[0])%3, fmul(W[g[0]],h[1])^g[1])
idx={g:i for i,g in enumerate(els)}
M=[[idx[mul(g,h)] for h in els] for g in els]
ID=idx[(0,0)]; INV=[next(b for b in range(12) if M[a][b]==ID) for a in range(12)]
U=[u for u in range(12) if u!=ID]; UI={u:i for i,u in enumerate(U)}
Zs=[idx[(k,0)] for k in range(3)]
# right cosets Z g
cos={}; cosl=[]
for g in range(12):
    c=frozenset(M[z][g] for z in Zs)
    if c not in cos: cos[c]=len(cosl); cosl.append(sorted(c))
cid=[None]*12
for c,i in cos.items():
    for g in c: cid[g]=i
def cosmul(c,u): return cid[M[cosl[c][0]][u]]
# A-part configurations: per coset one of (3 elements, M8, M9)
vecs=collections.Counter()
for opt in itertools.product(range(5),repeat=4):
    D6=[cosl[c][o] for c,o in enumerate(opt) if o<3]
    X8=[c for c,o in enumerate(opt) if o==3]; X9=[c for c,o in enumerate(opt) if o==4]
    v=[0]*11
    for e in D6:
        for e2 in D6:
            if e!=e2: v[UI[M[INV[e]][e2]]]+=1
    for X in (X8,X9):
        for c in X:
            for u in U:
                if cosmul(c,u) in X: v[UI[u]]+=1
    if max(v)<=4: vecs[tuple(v)]+=1
AB=collections.Counter()
for v,n in vecs.items():
    for v2,n2 in vecs.items():
        s=tuple(a+b for a,b in zip(v,v2))
        if max(s)<=4: AB[s]+=n*n2
print("A-configs with self<=4:",sum(vecs.values()),"distinct AB vectors:",len(AB))
# block 1: restricted growth strings over the 12 elements
total=0; nparts=0
f=[0]*12; s=[0]*11
def rec(h,nb):
    global total,nparts
    if h==12:
        nparts+=1
        need=tuple(4-x for x in s)
        n=AB.get(need,0)
        if n:
            lab=1
            for i in range(nb): lab*=5-i
            total+=lab*n
        return
    for j in range(min(nb+1,5)):
        d=[]
        for h2 in range(h):
            if f[h2]==j: d.append(UI[M[INV[h2]][h]]); d.append(UI[M[INV[h]][h2]])
        for u in d: s[u]+=1
        if max(s)<=4:
            f[h]=j; rec(h+1,max(nb,j+1))
        for u in d: s[u]-=1
rec(0,0)
print("partitions with self<=4:",nparts,"rows (ordered columns):",total)
