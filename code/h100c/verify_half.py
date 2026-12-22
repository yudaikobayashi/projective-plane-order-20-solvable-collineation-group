# verify_half.py -- independent re-check of half.cpp output (written separately, different search order).
# For every ROW1 line: (1) check the row-1 equation sum_j D^{-1}D = 20 + 2(Q-U) from scratch,
# (2) search row 2 again (cosets in reverse order, ordered differences, numpy-free plain Python).
# usage: python verify_half.py E alpha beta ua ub tag   |   python verify_half.py C eps tag
import sys
from collections import Counter
a=sys.argv
if a[1]=='E':
    al,be,ua,ub=map(int,a[2:6])
    def dec(x): return (x//25,(x%25)//5,x%5)
    def enc(e,p,q): return e*25+p*5+q
    def mul(x,y):
        e,p,q=dec(x); e2,p2,q2=dec(y)
        if e: p2=p2*al%5; q2=q2*be%5
        return enc((e+e2)%2,(p+p2)%5,(q+q2)%5)
    U=[enc(0,k*ua%5,k*ub%5) for k in range(5)]
else:
    eps=int(a[2])
    def mul(x,y):
        e,p=divmod(x,25); e2,p2=divmod(y,25)
        if e: p2=p2*eps%25
        return ((e+e2)%2)*25+(p+p2)%25
    U=[5*k for k in range(5)]
tag=a[-1]
Q=range(50)
M=[[mul(x,y) for y in Q] for x in Q]
inv=[next(y for y in Q if M[x][y]==0) for x in Q]
Uset=set(U)
coset=[min(M[x][u] for u in U) for x in Q]
cos_elems={}
for x in Q: cos_elems.setdefault(coset[x],[]).append(x)
target={g:2 for g in Q if g not in Uset}
nrow=0; nsol=0; bad=0
def search(D1):
    # row 2: columns 3,2,1,0 ; cross[g] = #{d in D1j, d' in D2j : d^-1 d' = g}, own[g] ordered differences within D2j
    free=[sorted(set(cos_elems)-set(coset[x] for x in D1[j]),reverse=True) for j in range(4)]
    cross=[0]*50; own=[0]*50; D2=[[] for _ in range(4)]
    order=[(j,c) for j in (0,1,2,3) for c in free[j]]
    cnt=0
    def rec(t):
        nonlocal cnt
        if t==len(order):
            if all(cross[g]==2 and own[g]==2 for g in target): cnt+=1
            return
        j,c=order[t]
        for x in cos_elems[c]:
            ch=[]; ok=True
            for d in D1[j]:
                g=M[inv[d]][x]; cross[g]+=1; ch.append(('c',g))
                if cross[g]>2 or g in Uset: ok=False
            for d in D2[j]:
                g=M[inv[d]][x]; h=M[inv[x]][d]; own[g]+=1; own[h]+=1; ch.append(('o',g)); ch.append(('o',h))
                if own[g]>2 or own[h]>2 or g in Uset: ok=False
            if ok:
                D2[j].append(x); rec(t+1); D2[j].pop()
            for k,g in ch:
                if k=='c': cross[g]-=1
                else: own[g]-=1
    rec(0)
    return cnt
import os
done=0
ck='verify_%s.done'%tag
if os.path.exists(ck): done=int(open(ck).read().split()[0]); nsol=int(open(ck).read().split()[1])
for line in open('half_%s.sol'%tag):
    if not line.startswith('ROW1'): continue
    nrow+=1
    if nrow<=done: continue
    D1=[[int(t) for t in part.split()] for part in line.split('|')[1:]]
    assert [len(d) for d in D1]==[7,6,4,3]
    c=Counter()
    for D in D1:
        assert len(set(coset[x] for x in D))==len(D)
        for x in D:
            for y in D:
                if x!=y: c[M[inv[x]][y]]+=1
    if dict(c)!=target: bad+=1
    nsol+=search(D1)
    if nrow%200==0:
        open(ck,'w').write('%d %d\n'%(nrow,nsol)); print(nrow,'rows, bad',bad,', half-arrays',nsol,flush=True)
open(ck,'w').write('%d %d\n'%(nrow,nsol))
print('VERIFY %s: rows %d, rows failing the row equation %d, half-arrays %d'%(tag,nrow,bad,nsol))

