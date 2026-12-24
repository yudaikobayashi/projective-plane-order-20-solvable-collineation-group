# d00x.py — independent enumeration of the D_00 seeds of type (3,1) (S-block of the fat row A_0), by walks and cliques.
# [hand] a line L through R_0: L ∩ v^t L (t = 1,2) is an affine point on a c-line of A_0, so the walk G_L has exactly one
#        coincidence G(s) = G(s-1) and exactly one G(s) = G(s-2).
# Walks mod walk translation (x(G(0)) = 0).  Seed = 4 walks: distinct classes at each s, PO masks disjoint, (I) pairwise.
# Every seed is equivalent (1920 relabellings + class translations) to one containing an orbit representative walk in normal form.
import itertools, sys
def po(g):
    S=set()
    for t in (1,2):
        for s in range(5):
            a=g[s]; b=g[(s-t)%5]; k=(t,a//5,b//5,(a-b)%5)
            if k in S: return None
            S.add(k)
    return frozenset(S)
def iok(g,e,a0=0):
    for a in range(a0,5):
        seen=set()
        for s in range(5):
            p=g[s]; q=e[(s+a)%5]
            if p//5==q//5:
                d=(p-q)%5
                if d in seen: return False
                seen.add(d)
    return True
W=[]
for r0 in range(4):
    for rest in itertools.product(range(20),repeat=4):
        g=(r0*5,)+rest
        if sum(1 for s in range(5) if g[s]==g[s-1])!=1: continue
        if sum(1 for s in range(5) if g[s]==g[s-2])!=1: continue
        P=po(g)
        if P is None or not iok(g,g,1): continue
        W.append((g,P))
print('walks',len(W),flush=True)
perms=list(itertools.permutations(range(4)))
def wnorm(g):
    first={}; out=[]
    for p in g:
        e,x=divmod(p,5)
        if e not in first: first[e]=x
        out.append(e*5+(x-first[e])%5)
    return tuple(out)
def wcanon(g):
    best=None
    for pi in perms:
        for rx in range(1,5):
            for k in range(5):
                for qs in range(1,5):
                    h=tuple(pi[g[(qs*s+k)%5]//5]*5+(rx*(g[(qs*s+k)%5]%5))%5 for s in range(5))
                    h=wnorm(h)
                    if best is None or h<best: best=h
    return best
reps=sorted({wcanon(g) for g,_ in W})
print('orbit representatives of walks',len(reps),flush=True)
def normal(ws):
    h=[None]*4
    for w in ws: h[w[0]//5]=w
    comp=list(range(8)); pot=[0]*8
    for j in range(4):
        for s in range(5):
            e,x=divmod(h[j][s],5)
            if comp[e]!=comp[4+j]:
                d=(-(x+pot[e]+pot[4+j]))%5; cb=comp[4+j]; ca=comp[e]
                for z in range(8):
                    if comp[z]==cb:
                        pot[z]=(pot[z]+(d if z>=4 else -d))%5; comp[z]=ca
    return tuple((h[j][s]//5)*5+(h[j][s]%5+pot[h[j][s]//5]+pot[4+j])%5 for j in range(4) for s in range(5))
found=set(); ncl=0
def cls(g): return tuple(p//5 for p in g)
for w1 in reps:
    P1=po(w1); c1=cls(w1)
    # every translate of every walk (w1 is pinned, so other walks keep their translation freedom only via the normal form;
    # pinning w1 exactly removes the class translations of the classes it visits; the others are removed by normal())
    C=[]
    for g,P in W:
        c=cls(g)
        if any(c[s]==c1[s] for s in range(5)) or (P&P1) or not iok(w1,g): continue
        C.append((g,P,c))
    def ext(ch,cand):
        global ncl
        if len(ch)==4:
            ncl+=1; found.add(normal([w1]+[x[0] for x in ch[1:]])); return
        for i,(g,P,c) in enumerate(cand):
            nc=[y for y in cand[i+1:] if not any(c[s]==y[2][s] for s in range(5)) and not (P&y[1]) and iok(g,y[0])]
            if len(ch)+1+len(nc)>=4: ext(ch+[(g,P,c)],nc)
    ext([(w1,P1,c1)],C)
    print('rep',w1,'compatible',len(C),'cliques so far',ncl,'normal forms',len(found),flush=True)
open('d00x_nf.txt','w').write(''.join('0 0 0 | '+' '.join(map(str,t))+'\n' for t in sorted(found)))
