# Control for the double counting of notes/n1.md (section 2) in a real plane: PG(2,16), H = <tau> = Z4,
# tau(x,y) = (x^4 + a, y^4), a not in F4;  t = tau^2 = translation by (a+a^4, 0): elation, centre c = direction of the lines y = const, axis l = line at infinity.
# Same shape as Z10 in order 20: H cyclic, t an elation of order 2, H semiregular off l, tau fixes c and 4 more points of l,
# the other 12 points of l form 6 orbits of length 2 (stabiliser <t>).
# Formulas checked (n = 16, |H| = 4, orbits X of H on points of non-fixed lines through c):
#   each X meets, at every fixed R, the lines of exactly one H-orbit of lines through R, once each;
#   sum_j p_{k,j} = 2 for every k;  sum p^2 = 14;  same kappa: p.p' = 2 - s;  different kappa: p.p' = 4 - s.
import itertools
# GF(16) = F2[w]/(w^4+w+1)
def mul(a,b):
    r=0
    for i in range(4):
        if (b>>i)&1: r^=a<<i
    for i in range(7,3,-1):
        if (r>>i)&1: r^=0b10011<<(i-4)
    return r
def pw(a,k):
    r=1
    for _ in range(k): r=mul(r,a)
    return r
F=range(16)
F4=[x for x in F if pw(x,4)==x]
a=next(x for x in F if x not in F4)
tau=lambda p:(pw(p[0],4)^a, pw(p[1],4))
pts=[(x,y) for x in F for y in F]
def orbit(p):
    o=[p]; q=tau(p)
    while q!=p: o.append(q); q=tau(q)
    return o
assert all(len(orbit(p))==4 for p in pts)          # semiregular off l
# affine lines not through c: slope s (y = s x + b, s != 0) and vertical (x = x0); as frozensets of points
lines={}
for s in F:
    if s==0: continue
    for b in F: lines[('s',s,b)]=frozenset((x,mul(s,x)^b) for x in F)
for x0 in F: lines[('v',x0)]=frozenset((x0,y) for y in F)
def limg(L): return frozenset(tau(p) for p in L)
inv={v:k for k,v in lines.items()}
dirn=lambda key: key[1] if key[0]=='s' else 'inf'
fixed_dirs=[d for d in list(F4)[0:]+['inf'] if d!=0]
fixed_dirs=[d for d in fixed_dirs]
assert len(fixed_dirs)==4
# line orbits
lorb={}
for k,L in lines.items():
    o=[k]; M=limg(L)
    while inv[M]!=k: o.append(inv[M]); M=limg(M)
    assert len(o)==4
    rep=min(o,key=str)
    for kk in o: lorb[kk]=rep
# point orbits on non-fixed lines through c (y = y0, y0 not in F4); kappa = {y0, y0^4}
X={}
for p in pts:
    if p[1] in F4: continue
    o=orbit(p); rep=min(o); X.setdefault(rep,frozenset(o))
Xs=list(X.values())
kap=lambda S: frozenset(p[1] for p in S)
assert len(Xs)==48
classes=sorted({lorb[k] for k in lines if dirn(k) not in fixed_dirs},key=str)       # H-orbits of lines through non-fixed points of l
kcls=lambda rep: frozenset({dirn(rep), pw(dirn(rep),4)})
assert len(classes)==48
def pvec(S): return [len(S & lines[c]) for c in classes]
def eps(S):
    e=[]
    for d in fixed_dirs:
        orbs=sorted({lorb[k] for k in lines if dirn(k)==d},key=str)
        hit=[o for o in orbs if len(S & lines[o])>0]
        assert len(hit)==1 and all(len(S & lines[k])==1 for k in lines if lorb[k]==hit[0])
        e.append(hit[0])
    return e
P={S:pvec(S) for S in Xs}; E={S:eps(S) for S in Xs}
ks=sorted({kcls(c) for c in classes},key=str); assert len(ks)==6
for S in Xs:
    for kk in ks: assert sum(v for v,c in zip(P[S],classes) if kcls(c)==kk)==2
    assert sum(v*v for v in P[S])==14
for S,T in itertools.combinations(Xs,2):
    s=sum(1 for x,y in zip(E[S],E[T]) if x==y)
    d=sum(x*y for x,y in zip(P[S],P[T]))
    assert d==(2-s if kap(S)==kap(T) else 4-s),(d,s)
print("PG(2,16) control: ALL OK  (48 orbits X, 48 classes, 4 fixed points of l besides c)")
