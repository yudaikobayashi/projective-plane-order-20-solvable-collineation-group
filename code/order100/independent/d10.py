import itertools, numpy as np
# D10 as (r,f): x -> (-1)^f x + r on Z5 ; compose as functions
els=[(r,f) for f in (0,1) for r in range(5)]
def mul(a,b):  # a∘b
    r1,f1=a; r2,f2=b
    return ((r1 + (r2 if f1==0 else -r2))%5, f1^f2)
def inv(a):
    for b in els:
        if mul(a,b)==(0,0): return b
idx={e:i for i,e in enumerate(els)}
M=np.zeros((10,10,10),dtype=np.int64)  # M[x,y,k]=1 if x^-1 y = k
for x in els:
    for y in els:
        M[idx[x],idx[y],idx[mul(inv(x),y)]]=1
# all ±1 vectors, autocorrelation
V=np.array(list(itertools.product([1,-1],repeat=10)))
AC=np.einsum('ax,ay,xyk->ak',V,V,M)
from collections import Counter
need=np.zeros(10,dtype=np.int64); need[0]=20
keys=Counter(map(tuple,AC))
cnt=0
for k,c in keys.items():
    t=tuple(need-np.array(k))
    if t in keys: cnt+=c*keys[t]
print("D10 complementary pairs", cnt)
# same for Z10
M2=np.zeros((10,10,10),dtype=np.int64)
for x in range(10):
    for y in range(10): M2[x,y,(y-x)%10]=1
AC2=np.einsum('ax,ay,xyk->ak',V,V,M2)
keys=Counter(map(tuple,AC2)); cnt=0
for k,c in keys.items():
    t=tuple(need-np.array(k))
    if t in keys: cnt+=c*keys[t]
print("Z10 complementary pairs", cnt)
