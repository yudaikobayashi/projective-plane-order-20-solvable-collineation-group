# Independent check of Lemmas Q*, Q2 for 2O and SL(2,3) (notes/charparity2.md §6, §7): all G-sets on l minus {C}.
# Independent implementation: 2O as unit quaternions, irreps from SU(2) symmetric powers + S4 rotation rep.
import itertools, math, cmath, sys
from fractions import Fraction

# ---------- group: 48 unit quaternions ----------
def qmul(a, b):
    a0,a1,a2,a3 = a; b0,b1,b2,b3 = b
    return (a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
            a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0)
def key(q): return tuple(round(x*1e6) for x in q)
els = []
for i in range(4):
    for s in (1,-1):
        v=[0,0,0,0]; v[i]=s; els.append(tuple(v))
for s in itertools.product((1,-1),repeat=4):
    els.append(tuple(x/2 for x in s))
r = 1/math.sqrt(2)
for i,j in itertools.combinations(range(4),2):
    for s,t in itertools.product((1,-1),repeat=2):
        v=[0,0,0,0]; v[i]=s*r; v[j]=t*r; els.append(tuple(v))
assert len(els)==48
idx = {key(q):n for n,q in enumerate(els)}
N=48
mul=[[idx[key(qmul(els[a],els[b]))] for b in range(N)] for a in range(N)]
e = idx[key((1,0,0,0))]; z = idx[key((-1,0,0,0))]
inv=[next(b for b in range(N) if mul[a][b]==e) for a in range(N)]
def order(a):
    k,x=1,a
    while x!=e: x=mul[x][a]; k+=1
    return k
def pw(a,m):
    x=e
    for _ in range(m % order(a)): x=mul[x][a]
    return x

def analyse(G, name):
    """G: list of element indices forming a subgroup containing z."""
    Gs=set(G)
    # subgroups: closure of pairs
    def close(gens):
        S={e}; frontier=[e]
        while frontier:
            x=frontier.pop();
            for g in gens:
                y=mul[x][g]
                if y not in S: S.add(y); frontier.append(y)
        return frozenset(S)
    subs=set()
    for a in G:
        for b in G: subs.add(close([a,b]))
    # conj classes of subgroups
    def conj(S,g): return frozenset(mul[mul[g][s]][inv[g]] for s in S)
    reps=[]; seen=set()
    for S in sorted(subs,key=len):
        if S in seen: continue
        cl={conj(S,g) for g in G}; seen|=cl; reps.append(S)
    # characters
    sign={a:(1 if a in hur else -1) for a in G}
    tr={a:2*els[a][0] for a in G}
    def symk(k,a):
        t=tr[a]; c0,c1=1.0,t
        if k==0: return c0
        for _ in range(k-1): c0,c1=c1,t*c1-c0
        return c1
    chars={}
    chars['1']={a:1 for a in G}
    if name=='2O': chars['sgn']=dict(sign)
    chars['rho2']={a:symk(1,a) for a in G}
    chars['rho3(Sym2)']={a:symk(2,a) for a in G}
    chars['rho4(Sym3)']={a:symk(3,a) for a in G}
    chars['Sym4']={a:symk(4,a) for a in G}
    if name=='2O':
        chars['rho2*sgn']={a:symk(1,a)*sign[a] for a in G}
        chars['3*sgn']={a:symk(2,a)*sign[a] for a in G}
        chars['2(S3)']={a:symk(4,a)-chars['3*sgn'][a] for a in G}
    else:
        # SL(2,3): add order-3 linear chars via Q8 quotient
        q8={a for a in G if order(a) in (1,2,4)}
        rho=next(a for a in G if order(a)==3)
        w=cmath.exp(2j*math.pi/3)
        lin={}
        for a in G:
            for k in range(3):
                x=mul[pw(rho,k)][inv[a]] if False else None
        # coset of a mod Q8: find k with rho^-k a in Q8
        def cls(a):
            for k in range(3):
                if mul[pw(rho,(3-k)%3)][a] in q8: return k
        chars['w']={a:w**cls(a) for a in G}
        chars['w2']={a:w**(2*cls(a)) for a in G}
        chars['rho2*w']={a:symk(1,a)*w**cls(a) for a in G}
        chars['rho2*w2']={a:symk(1,a)*w**(2*cls(a)) for a in G}
        del chars['Sym4']; del chars['rho4(Sym3)']
    n=len(G)
    ip=lambda c,d: sum(c[a]*complex(d[a]).conjugate() for a in G)/n
    irr={}
    for k,c in chars.items():
        nrm=ip(c,c)
        if abs(nrm-1)<1e-9: irr[k]=c
    print(name,'order',n,'irreducible:',list(irr),'sum d^2 =',round(sum(abs(c[e])**2 for c in irr.values())))
    fs={k:round((sum(c[mul[a][a]] for a in G)/n).real) for k,c in irr.items()}
    print(' FS indicators',fs)
    return reps, irr, fs

hur={idx[key(q)] for q in els[:24]}  # 2T = SL(2,3)
G48=list(range(N)); G24=sorted(hur)

def fixG(H,g,G):
    # number of cosets xH fixed by g
    Hs=H
    return sum(1 for x in G if mul[mul[inv[x]][g]][x] in Hs)//len(H)

def qr(a,p): a%=p; return a!=0 and pow(a,(p-1)//2,p)==1

def check(orbits, G, irr, fs, p, verbose=False):
    """orbits: list of stabilizer subgroups (frozensets). returns list of violated conditions."""
    n=len(G); bad=[]
    fix={g:sum(fixG(H,g,G) for H in orbits) for g in G}
    for k,c in irr.items():
        rr=sum(c[g]*fix[g] for g in G)/n
        rint=round(rr.real) if isinstance(rr,complex) else round(rr)
        # applicability of Q*
        applicable = fs[k]!=0
        if fs[k]==0:
            for j in range(1,40):
                m=pow(p,j)
                if all(abs(complex(c[pw(g,m)])-complex(c[g]).conjugate())<1e-9 for g in G): applicable=True;break
        if k!='1' and applicable and rint%2: bad.append(f'Q*:{k} r={rint}')
        # Q2 for real linear chars (trivial / order 2)
        if abs(c[e]-1)<1e-9 and fs[k]==1:
            sel=[H for H in orbits if all(abs(c[h]-1)<1e-9 for h in H)]
            prod=1
            for H in sel: prod*= n//len(H)
            rcount=len(sel)
            if k=='1': s=(-1)**((rcount-1)//2)
            else: s=(-1)**(rcount//2)
            if not qr(prod*s,p): bad.append(f'Q2:{k}')
    return bad

if __name__=='__main__':
    reps,irr,fs=analyse(G48,'2O')
    # --- n=20 configuration for 2O ---
    Z3=[H for H in reps if len(H)==3][0]; one=[H for H in reps if len(H)==1][0]
    Gfull=frozenset(G48)
    withz=[H for H in reps if z in H]
    rho=next(a for a in G48 if order(a)==3)
    def nm(H):
        o=sorted(order(a) for a in H); return f'|H|={len(H)} ords={sorted(set(o))} n4={o.count(4)}'
    print('subgroup classes containing z:')
    for H in withz: print('  ',nm(H),'orbit len',48//len(H),'fix(rho)=',fixG(H,rho,G48))
    base=[Gfull,Z3]+[one]*8   # C, off-line Z3 orbit (16), 8 regular
    # sanity: off-line fixed points of rho = 4
    assert fixG(Z3,rho,G48)==4
    cand=[H for H in withz if 48//len(H)<=20]
    sols=[]
    def rec(i,rem,cur):
        if rem==0: sols.append(list(cur)); return
        if i==len(cand): return
        L=48//len(cand[i])
        for k in range(rem//L+1):
            rec(i+1,rem-k*L,cur+[cand[i]]*k)
    rec(0,20,[])
    print('G-sets of size 20 on l\\{C}:',len(sols))
    surv=[];surv3=[];surv16=[]
    for s in sols:
        f3=sum(fixG(H,rho,G48) for H in s)
        b=check(base+s,G48,irr,fs,5)
        lemma=all(max(len(H)&-len(H),1)<=4 for H in s)  # 2-part of stabilizer <=4
        tag=(f3==2, lemma)
        if not b:
            surv.append(s)
            if f3==2: surv3.append(s)
            if f3==2 and lemma: surv16.append(s)
        if f3==2 and lemma:
            print('  lemma16.1-compatible, f3=2:',[48//len(H) for H in s],'violations:',b)
    print('survive Q*,Q2 (no 3-elt constraint):',len(surv))
    print('survive with fix(rho) on l\\{C} = 2:',[[ (48//len(H),nm(H)) for H in s] for s in surv3])
    print('survive also lemma 16.1:',len(surv16))
    # fixed points of the two classes of elements of order 4 in Q8, for each shape surviving without Lemma 16.1
    for s in surv3:
        q8a=[a for a in G48 if order(a)==4 and a in hur][0]; q8b=[a for a in G48 if order(a)==4 and a not in hur][0]
        print('  shape without Lemma 16.1: f_a=',sum(fixG(H,q8a,G48) for H in base+s),' f_b=',sum(fixG(H,q8b,G48) for H in base+s))

# ---------- control: 2O <= SL(2,p) (p = +-1 mod 8) and SL(2,3) <= SL(2,p) acting on PG(2,p) by diag(A,1) ----------
def control(p, G, name, irr, fs):
    a=b=None
    for x in range(p):
        for y in range(p):
            if (x*x+y*y+1)%p==0: a,b=x,y;break
        if a is not None: break
    s2=next((x for x in range(p) if (x*x-2)%p==0),None)
    i2=pow(2,p-2,p)
    I=[[1,0],[0,1]];Iq=[[0,1],[p-1,0]];Jq=[[a,b],[b,(-a)%p]]
    def mm(X,Y): return [[sum(X[r][k]*Y[k][c] for k in range(2))%p for c in range(2)] for r in range(2)]
    Kq=mm(Iq,Jq)
    def coef(x):
        if abs(x)<1e-9: return 0
        sg=1 if x>0 else -1
        if abs(abs(x)-1)<1e-9: v=1
        elif abs(abs(x)-0.5)<1e-9: v=i2
        else: v=pow(s2,p-2,p)
        return (sg*v)%p
    mats={}
    for g in G:
        c=[coef(x) for x in els[g]]
        M=[[ (c[0]*I[r][cc]+c[1]*Iq[r][cc]+c[2]*Jq[r][cc]+c[3]*Kq[r][cc])%p for cc in range(2)] for r in range(2)]
        mats[g]=M
    for g in G:
        for h in G:
            assert mm(mats[g],mats[h])==mats[mul[g][h]]
    assert len({str(m) for m in mats.values()})==len(G)
    def norm(v):
        for t in v:
            if t%p:
                iv=pow(t,p-2,p); return tuple(x*iv%p for x in v)
    pts=sorted({norm(v) for v in itertools.product(range(p),repeat=3) if any(v)})
    def act(g,v):  # point: diag(A,1) v
        M=mats[g]; return norm((M[0][0]*v[0]+M[0][1]*v[1], M[1][0]*v[0]+M[1][1]*v[1], v[2]))
    def actl(g,u): # line u (row): u * diag(A,1)^{-1}
        M=mats[inv[g]]; return norm((u[0]*M[0][0]+u[1]*M[1][0], u[0]*M[0][1]+u[1]*M[1][1], u[2]))
    res=[]
    for which,f in (('points',act),('lines',actl)):
        seen=set(); stabs=[]
        for v in pts:
            if v in seen: continue
            orb={f(g,v) for g in G}; seen|=orb
            stabs.append(frozenset(g for g in G if f(g,v)==v))
        bad=check(stabs,G,irr,fs,p)
        res.append((which,len(stabs),sorted(len(G)//len(H) for H in stabs),bad))
    print(f'control {name} on PG(2,{p}):')
    for which,k,lens,bad in res:
        print(f'   {which}: {k} orbits, lengths {lens}; violations: {bad if bad else "none"}')

if __name__=='__main__':
    for p in (7,17,23): control(p,G48,'2O',irr,fs)
    reps24,irr24,fs24=analyse(G24,'SL(2,3)')
    for p in (5,7,11,13): control(p,G24,'SL(2,3)',irr24,fs24)
