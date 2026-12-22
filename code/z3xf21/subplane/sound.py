# Soundness check: a survivor (F, D', S_X) gives rows phi_0 (the subplane) and three free rows in the format of direct LOG section 1/3.
# Check (P) and (S) of that LOG among these 4 rows, and the psi-relation phi_{pi(i)}(4x) = sigma(phi_i(x)).
import sys; sys.path.insert(0,'.')
from filt import *
D=frozenset({3,6,7,12,14}); Dm=frozenset((-x)%21 for x in D)
for line in open('filt_out.txt'):
    if not line.startswith('SURV'): continue
    name=line.split()[1]; Dp=D if name=='D' else Dm
    base=parse(line[line.index(']')+1:]); 
    for tvec in SX(base,Dp):
        C=[];tj=[]
        for B,t in zip(base,tvec):
            b=B;tt=t
            for r in range(3): C.append(b);tj.append(tt);b=frozenset(psi(p) for p in b);tt=4*tt%21
        # labels: 0 for D', label t for the tangent through X touching at Q_t
        phi={}
        phi['s']={x:(0 if x in Dp else x) for x in range(1,21)}
        for k in range(3):
            phi[k]={}
            for j in range(15):
                for (x,kk) in shift(C[j],tj[j]):
                    if kk==k: phi[k][x]=tj[j]
            assert sorted(phi[k])==list(range(1,21))
        rows=['s',0,1,2]
        okP=all(len({phi[r][x] for r in rows})==4 for x in range(1,21))
        okS=True
        for i in rows:
            for k in rows:
                for e in range(1,21):
                    n=sum(1 for x in range(1,21) if (x-e)%21!=0 and phi[i][x]==phi[k][(x-e)%21])
                    if n!=1: okS=False
        okpsi=all(phi[(k+1)%3][4*x%21]==4*phi[k][x]%21 for k in range(3) for x in range(1,21)) and all(phi['s'][4*x%21]==4*phi['s'][x]%21 for x in range(1,21))
        use={}
        for k in range(3):
            for x in range(1,21): use[phi[k][x]]=use.get(phi[k][x],0)+1
        print(name,tvec,'(P)',okP,'(S)',okS,'psi',okpsi,'each tangent label 4 times:',set(use.values())=={4} and len(use)==15)
