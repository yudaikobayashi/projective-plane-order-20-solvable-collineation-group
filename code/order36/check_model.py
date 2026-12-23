# check_model.py — 段 A・B・C の式が K の水準の条件(LOG §2)の押し出しになっているかを、5 つの群で数値的に確かめる。
#  (1) K -> Kb = K/Z が orbc2 の mulb(sgn)と同型な積になっていること
#  (2) 乱数の行 f, f' で、sum_j D_j D'_j^{-1} の Kb への押し出し = conv(E, E')
#  (3) 目標: K の水準の目標(2(K-1) - 列 * の項 - phi の項)を足し上げた値が、
#      段 A (50, 44, 30, 32, 24)、段 B (18, 8, -2, 8)、段 C (pairTarget, selfTarget) の式と一致すること
import random, itertools
random.seed(1)
def build(type):
    def addM(a,b):
        return (a+b)%9 if type<=1 else ((a//3+b//3)%3)*3+(a%3+b%3)%3
    def alpha(m):
        if type in (0,2): return m
        if type==1: return (9-m)%9
        if type==3: return ((3-m//3)%3)*3+(3-m%3)%3
        return (m//3)*3+(3-m%3)%3
    mul=[[0]*18 for _ in range(18)]
    for a in range(18):
        for b in range(18):
            m,e,m2,e2=a%9,a//9,b%9,b//9
            mul[a][b]=(e^e2)*9+addM(m, alpha(m2) if e else m2)
    inv=[next(b for b in range(18) if mul[a][b]==0) for a in range(18)]
    return mul,inv
def kb(sgn):
    mul=[[0]*6 for _ in range(6)]
    for a in range(6):
        for b in range(6):
            x,e,x2,e2=a%3,a//3,b%3,b//3
            mul[a][b]=(e^e2)*3+(x+((3-x2) if (e and sgn<0) else x2))%3
    inv=[next(b for b in range(6) if mul[a][b]==0) for a in range(6)]
    return mul,inv
# (type, 商の写像 m -> x, sgn)
cases=[(0,lambda m:m%3,1),(1,lambda m:m%3,-1),(2,lambda m:m//3,1),(3,lambda m:m//3,-1),(4,lambda m:m//3,1),(4,lambda m:m%3,-1)]
def pairTarget(mulb,invb,tau1,m1,n1,tau2,m2,n2):
    T=[]
    for u in range(6):
        t=6-(2 if u==0 else 0)
        for x in (m1,n1):
            for y in (m2,n2):
                if x is not None and y is not None and mulb[x][invb[y]]==u: t-=1
        if tau1 and tau2 and tau1!=tau2 and u>=3: t-=3
        T.append(t)
    return T
def selfTarget(mulb,invb,tau,d):
    T=[]
    for u in range(6):
        t=6-(2 if u==0 else 0)+(18 if u==0 else 0)
        if tau==0:
            if u==d: t-=1
            if u==invb[d]: t-=1
        else:
            if u<3: t-=3
            if u==0: t+=1
        T.append(t)
    return T
for (type,qm,sgn) in cases:
    mul,inv=build(type); mulb,invb=kb(sgn)
    q=lambda g: (g//9)*3+qm(g%9)
    # (1)
    assert all(q(mul[a][b])==mulb[q(a)][q(b)] for a in range(18) for b in range(18)), 'hom'
    assert sorted(q(g) for g in range(18))==sorted(list(range(6))*3)
    # (2)
    for _ in range(200):
        f=[random.randrange(10) for _ in range(18)]; f2=[random.randrange(10) for _ in range(18)]
        G=[sum(1 for g in range(18) if f[g]==f2[mul[inv[u]][g]]) for u in range(18)]
        Gb=[0]*6
        for u in range(18): Gb[q(u)]+=G[u]
        E=[[0]*6 for _ in range(10)]; E2=[[0]*6 for _ in range(10)]
        for g in range(18): E[f[g]][q(g)]+=1; E2[f2[g]][q(g)]+=1
        cv=[sum(E[j][mulb[u][b]]*E2[j][b] for j in range(10) for b in range(6)) for u in range(6)]
        assert cv==Gb, (cv,Gb)
    # (3) 目標。行 0: tau 1 (n のみ)、行 1: tau 2 (m のみ)、行 2..9: (m, n)。m は M の全単射、n は uM の全単射。
    for _ in range(50):
        ms=list(range(9)); random.shuffle(ms); ns=list(range(9,18)); random.shuffle(ns)
        col=[]  # (tau, m, n)
        col.append((1,None,ns[0])); col.append((2,ms[0],None))
        for i in range(2,10): col.append((0,ms[i-1],ns[i-1]))
        def target(i,i2):
            # Y 部分の目標(K の元ごと)
            T=[0]*18
            ti,mi,ni=col[i]; t2,m2,n2=col[i2]
            for u in range(18):
                t = 2 if u!=0 else (20 if i==i2 else 0)
                for x in (mi,ni):
                    for y in (m2,n2):
                        if x is not None and y is not None and mul[x][inv[y]]==u: t-=1
                # phi: X_i I phi_{tau_i}、u X_i' I u phi_{tau_i'}
                if ti and t2:
                    same = (ti==t2)
                    if (same and u<9) or ((not same) and u>=9): t-=1
                T[u]=t
            return T
        for i in range(10):
            for i2 in range(10):
                T=target(i,i2)
                sS=sum(T); sD=sum(T[:9])-sum(T[9:])
                si=(i<2); s2=(i2<2)
                if i==i2:
                    assert sS==(44 if si else 50), ('S self',i,sS)
                    assert sD==(8 if si else 18), ('D self',i,sD)
                else:
                    expS = 24 if (si and s2) else 32 if (si or s2) else 30
                    assert sS==expS, ('S pair',i,i2,sS)
                    assert sD==(8 if (si and s2) else -2), ('D pair',i,i2,sD)
                Tb=[0]*6
                for u in range(18): Tb[q(u)]+=T[u]
                ti,mi,ni=col[i]; t2,m2,n2=col[i2]
                qq=lambda x: None if x is None else q(x)
                if i==i2:
                    d = mulb[q(mi)][invb[q(ni)]] if ti==0 else 0
                    assert Tb==selfTarget(mulb,invb,ti,d), ('C self',type,i,Tb,selfTarget(mulb,invb,ti,d))
                else:
                    assert Tb==pairTarget(mulb,invb,ti,qq(mi),qq(ni),t2,qq(m2),qq(n2)), ('C pair',type,i,i2)
    print('type',type,'sgn',sgn,'OK')
