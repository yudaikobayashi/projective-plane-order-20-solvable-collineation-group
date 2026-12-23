# pg8_control.py — 模型(LOG §2)を実在の平面で確かめる。PG(2, 8) に H = <sigma> x <u> = Z3 x Z4:
#   sigma = Frobenius(PG(2,2) を点ごとに固定、位数 3)、u = GL(3,2) の位数 4 の元、t = u^2 は elation。
#   n = 8 では |M| = 3、K = H/<t> = Z6、l∖F は 6 点、水準は 4 個、STD_2[8; 4]。
# 確かめること: 軌道の形、D_ij の分割、列 * と行 11 の形、phi・psi の乗り方、条件(§2.2)の式そのもの。
import itertools
# GF(8) = F2[x]/(x^3+x+1)
def gmul(a,b):
    r=0
    for i in range(3):
        if (b>>i)&1: r^=a<<i
    for i in (4,3):
        if (r>>i)&1: r^=0b1011<<(i-3)
    return r
ginv={a:next(b for b in range(1,8) if gmul(a,b)==1) for a in range(1,8)}
def norm(v):
    for x in v:
        if x: 
            iv=ginv[x]; return tuple(gmul(iv,y) for y in v)
pts=sorted(set(norm(v) for v in itertools.product(range(8),repeat=3) if any(v)))
assert len(pts)==73
pid={p:i for i,p in enumerate(pts)}
def dot(a,p):
    r=0
    for x,y in zip(a,p): r^=gmul(x,y)
    return r
lines=[frozenset(i for i,p in enumerate(pts) if dot(a,p)==0) for a in pts]
lid={l:i for i,l in enumerate(lines)}
def frob(p): return tuple(gmul(x,x) for x in p)
U=[[1,1,0],[0,1,1],[0,0,1]]
def matact(A,p): return norm(tuple(__import__('functools').reduce(lambda r,k: r^(p[k] if A[i][k] else 0), range(3), 0) for i in range(3)))
sig=[pid[norm(frob(p))] for p in pts]
uu=[pid[matact(U,p)] for p in pts]
def comp(a,b): return [a[b[i]] for i in range(len(a))]
def power(a,k):
    r=list(range(len(a)))
    for _ in range(k): r=comp(a,r)
    return r
def lineperm(pp): return [lid[frozenset(pp[i] for i in l)] for l in lines]
tt=power(uu,2)
assert power(uu,4)==list(range(73)) and tt!=list(range(73))
assert comp(sig,uu)==comp(uu,sig)
sigL,uuL,ttL=lineperm(sig),lineperm(uu),lineperm(tt)
fixt=[i for i in range(73) if tt[i]==i]; ell=lid[frozenset(fixt)]
C=[i for i in range(73) if all(ttL[lid[l]]==lid[l] for l in lines if i in l)]; assert len(C)==1; C=C[0]
F=[i for i in range(73) if sig[i]==i]; assert len(F)==7
FL=[j for j in range(73) if sigL[j]==j]
assert C in F and ell in FL
# u は位数 4 で 1 点だけ固定
assert [i for i in range(73) if uu[i]==i]==[C]
# 点類・直線類
offl=[i for i in range(73) if i not in lines[ell]]
pcls=sorted(set(frozenset((i,tt[i])) for i in offl),key=sorted); assert len(pcls)==32
notC=[j for j in range(73) if C not in lines[j]]
lcls=sorted(set(frozenset((j,ttL[j])) for j in notC),key=sorted); assert len(lcls)==32
pc={c:i for i,c in enumerate(pcls)}; lc={c:i for i,c in enumerate(lcls)}
def inc(X,Y): return any(p in lines[l] for p in X for l in Y)
# K = Z6: 元 (k, i) -> sigma^i u^k、番号 3k + i。M = {k = 0}
def actP(g,X):
    k,i=divmod(g,3); pp=comp(power(sig,i),power(uu,k)); return frozenset(pp[x] for x in X)
def actL(g,Y):
    k,i=divmod(g,3); pp=comp(power(sigL,i),power(uuL,k)); return frozenset(pp[x] for x in Y)
def mul(a,b): return ((a//3+b//3)%2)*3+(a%3+b%3)%3
def inv(a): return next(b for b in range(6) if mul(a,b)==0)
Clines=[j for j in range(73) if C in lines[j] and j!=ell]
nonF_C=[j for j in Clines if j not in FL]; F_C=[j for j in Clines if j in FL]
assert len(nonF_C)==6 and len(F_C)==2
lpts=[i for i in lines[ell] if i!=C]; nonF_l=[i for i in lpts if i not in F]; F_l=[i for i in lpts if i in F]
assert len(nonF_l)==6 and len(F_l)==2
# K は l∖F の 6 点と F でない C-直線 6 本に正則
def actpt(g,x):
    k,i=divmod(g,3); return comp(power(sig,i),power(uu,k))[x]
def actln(g,x):
    k,i=divmod(g,3); return comp(power(sigL,i),power(uuL,k))[x]
assert len(set(actpt(g,nonF_l[0]) for g in range(6)))==6 and len(set(actln(g,nonF_C[0]) for g in range(6)))==6
m0=nonF_C[0]; R0=nonF_l[0]
R1=F_l[0]; R2=actpt(3,R1); assert R2==F_l[1]
m1=F_C[0]; m2=actln(3,m1); assert m2==F_C[1]
levels=[c for c in pcls if all(p in lines[m0] for p in c)]; assert len(levels)==4
Ys=[c for c in lcls if all(R0 in lines[l] for l in c)]; assert len(Ys)==4
psi1=[c for c in pcls if all(p in lines[m1] and p in F for p in c)]; assert len(psi1)==1; psi1=psi1[0]; psi2=actP(3,psi1)
X11=[c for c in pcls if all(p in lines[m1] and p not in F for p in c)]; assert len(X11)==3; X11=X11[0]
phi1=[c for c in lcls if all(R1 in lines[l] and l in FL for l in c)]; assert len(phi1)==1; phi1=phi1[0]; phi2=actL(3,phi1)
Yst=[c for c in lcls if all(R1 in lines[l] and l not in FL for l in c)]; assert len(Yst)==3; Yst=Yst[0]
# 行・列の並べ替え: 行 0 = phi1 に乗る水準、行 1 = phi2。列 0 = psi1 に乗る Y、列 1 = psi2
r0=[X for X in levels if inc(X,phi1)]; r1=[X for X in levels if inc(X,phi2)]
assert len(r0)==1 and len(r1)==1 and r0[0]!=r1[0]
levels=[r0[0],r1[0]]+[X for X in levels if X not in (r0[0],r1[0])]
c0=[Y for Y in Ys if inc(psi1,Y)]; c1=[Y for Y in Ys if inc(psi2,Y)]
assert len(c0)==1 and len(c1)==1 and c0[0]!=c1[0]
Ys=[c0[0],c1[0]]+[Y for Y in Ys if Y not in (c0[0],c1[0])]
nl=len(levels)
D=[[set(g for g in range(6) if inc(X,actL(g,Y))) for Y in Ys] for X in levels]
Dst=[set(g for g in range(6) if inc(X,actL(g,Yst))) for X in levels]
D11=[set(g for g in range(6) if inc(X11,actL(g,Y))) for Y in Ys]; D11st=set(g for g in range(6) if inc(X11,actL(g,Yst)))
M=set(range(3))
# 分割
for i in range(nl): assert sorted(g for j in range(nl) for g in D[i][j])==list(range(6))
for j in range(nl): assert sorted(g for i in range(nl) for g in D[i][j])==list(range(6))
# 列 *: 行 0 は n だけ、行 1 は m だけ、他は (m, n)。{m} = M, {n} = uM
assert len(Dst[0])==1 and not (Dst[0]&M) and len(Dst[1])==1 and Dst[1]<=M
for i in range(2,nl): assert len(Dst[i]&M)==1 and len(Dst[i]-M)==1
assert sorted(g for i in range(nl) for g in Dst[i])==list(range(6))
# 行 11
assert len(D11[0])==1 and not (D11[0]&M) and len(D11[1])==1 and D11[1]<=M
for j in range(2,nl): assert len(D11[j]&M)==1 and len(D11[j]-M)==1
assert len(D11st&M)==1 and len(D11st-M)==1
tau=[1,2]+[0]*(nl-2)
def coef(A,B,u): return sum(1 for a in A for b in B if mul(a,inv(b))==u)
# 条件(水準どうし)
for i in range(nl):
    for i2 in range(nl):
        for u in range(6):
            v=sum(coef(D[i][j],D[i2][j],u) for j in range(nl))+coef(Dst[i],Dst[i2],u)
            if tau[i] and tau[i2]:
                if (tau[i]==tau[i2] and u<3) or (tau[i]!=tau[i2] and u>=3): v+=1
            want = (2 if u else (8 if i==i2 else 0))
            assert v==want,(i,i2,u,v,want)
# 行 11 と水準、行 11 どうし
for i in range(nl):
    for u in range(6):
        assert sum(coef(D[i][j],D11[j],u) for j in range(nl))+coef(Dst[i],D11st,u)==2
for u in range(1,6):
    assert sum(coef(D11[j],D11[j],u) for j in range(nl))+coef(D11st,D11st,u)==(0 if u<3 else 2)
# psi の条件
for i in range(nl):
    w=2-(1 if i<2 else 0)
    assert len(D[i][0]&M)+len(D[i][1]-M)==w and len(D[i][0]-M)+len(D[i][1]&M)==w
# 双対(列どうし): coef_u(sum_i D_ij^{-1} D_ij') + 行 11 + psi = 2
def coefd(A,B,u): return sum(1 for a in A for b in B if mul(inv(a),b)==u)
for j in range(nl):
    for j2 in range(nl):
        for u in range(6):
            v=sum(coefd(D[i][j],D[i][j2],u) for i in range(nl))+coefd(D11[j],D11[j2],u)
            if j<2 and j2<2:
                if (j==j2 and u<3) or (j!=j2 and u>=3): v+=1
            want=(2 if u else (8 if j==j2 else 0))
            assert v==want,(j,j2,u,v,want)
print('PG(2,8), H = Z3 x Z4: all model conditions hold. S =',[[len(D[i][j]) for j in range(nl)] for i in range(nl)],' d =',[[len(D[i][j]&M)-len(D[i][j]-M) for j in range(nl)] for i in range(nl)])
# orbc2g の .sol と同じ書式で PG(2,8) の配列を出す(対照用)
print('PG rows:')
for i in range(nl):
    m=[g for g in Dst[i] if g<3]; nn_=[g for g in Dst[i] if g>=3]
    print(tau[i], m[0] if m else -1, nn_[0] if nn_ else -1, ':', ' '.join(''.join('1' if k in D[i][j] else '0' for k in range(6)) for j in range(nl)))
