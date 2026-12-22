# Control for Lemma B (Hall-Paige type): PG(2,16), u = A o (x->x^4), u^2 = elation, u fixes 4 points of l\{C}.
# Here r = n/4 = 4 is even, so the lemma gives no contradiction; we check the bookkeeping of the proof:
# for each pair of line orbits (alpha,beta) the invariant b takes every value of Z4 exactly once.
import itertools, sys
# GF(16) = GF(2)[x]/(x^4+x+1)
def mul(a,b):
    r=0
    while b:
        if b&1: r^=a
        a<<=1
        if a&16: a^=0b10011
        b>>=1
    return r
def pw(a,k):
    r=1
    for _ in range(k): r=mul(r,a)
    return r
inv={a:next(b for b in range(1,16) if mul(a,b)==1) for a in range(1,16)}
def norm(p):
    for i in range(3):
        if p[i]:
            s=inv[p[i]]; return tuple(mul(s,c) for c in p)
pts=sorted({norm(p) for p in itertools.product(range(16),repeat=3) if any(p)})
assert len(pts)==273
lines=pts  # line [a,b,c]: ax+by+cz=0
def on(p,l): return (mul(p[0],l[0])^mul(p[1],l[1])^mul(p[2],l[2]))==0
tr=lambda a: a^pw(a,4)
alpha=next(a for a in range(16) if tr(a)==1)
def u(p):
    x,y,z=(pw(c,4) for c in p)
    return norm((x^mul(alpha,z),y,z))
def upow(p,k):
    for _ in range(k): p=u(p)
    return p
# u^2 should be the elation (x+z,y,z), u of order 4
assert all(upow(p,2)==norm((p[0]^p[2],p[1],p[2])) for p in pts)
assert all(upow(p,4)==p for p in pts)
fixed=[p for p in pts if u(p)==p]
print("fixed points of u:",fixed)
C=(1,0,0); ell=(0,0,1)
R=[p for p in fixed if p!=C][:3]
ptsof={l:[p for p in pts if on(p,l)] for l in lines}
def uline(l):
    ps=ptsof[l]; a,b=u(ps[0]),u(ps[1])
    return next(m for m in lines if on(a,m) and on(b,m))
orbs=[];idx=[]
for k in range(3):
    Ls=[l for l in lines if on(R[k],l) and l!=ell]
    seen={};ob=[]
    for l in Ls:
        if l in seen: continue
        o=[l]
        for _ in range(3): o.append(uline(o[-1]))
        assert len(set(o))==4
        for g,m in enumerate(o): seen[m]=(len(ob),g)
        ob.append(o)
    orbs.append(ob); idx.append(seen)
    print("class",k,"orbits",len(ob))
aff=[p for p in pts if not on(p,ell)]
def coords(p):
    out=[]
    for k in range(3):
        l=next(m for m in idx[k] if on(p,m)); out.append(idx[k][l])
    return out
from collections import defaultdict
tab=defaultdict(set); sb=sc=sd=0; seen=set(); norb=0
for p in aff:
    if p in seen: continue
    o=[p]
    for _ in range(3): o.append(u(o[-1]))
    assert len(set(o))==4; seen.update(o); norb+=1
    (a,g1),(b_,g2),(c_,g3)=coords(p)
    b=(g2-g1)%4; c=(g3-g1)%4
    for q in o[1:]:
        (a2,h1),(b2,h2),(c2,h3)=coords(q); assert (a2,b2,c2)==(a,b_,c_) and (h2-h1)%4==b and (h3-h1)%4==c
    tab[('ab',a,b_)].add(b); tab[('ac',a,c_)].add(c); tab[('bc',b_,c_)].add((c-b)%4)
    sb+=b; sc+=c; sd+=(c-b)%4
assert all(v=={0,1,2,3} for v in tab.values()) and len(tab)==3*16
print("point orbits",norb,"sum b, c, c-b mod 4:",sb%4,sc%4,sd%4,"(6 r^2 mod 4 =",6*16%4,")")
print("OK: every (alpha,beta) pair of line orbits carries each value of Z4 once")
