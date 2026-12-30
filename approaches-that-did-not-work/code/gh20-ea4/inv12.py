# Further checks of the invariants on the GH(12; EA(4)) of gh12.json and on the 10 rows found for order 20.
import json, numpy as np, itertools, sys
def chars(M): return [1-2*(M&1), 1-2*(M>>1), (1-2*(M&1))*(1-2*(M>>1))]
def check(M,name):
    k,n=M.shape; m=n//4; H=[h.astype(np.int64) for h in chars(M)]
    ok_gh=all((np.bincount(M[i]^M[l],minlength=4)==m).all() for i in range(k) for l in range(i))
    P={(a,b):H[a]@H[b].T for a in range(3) for b in range(3) if a!=b}
    div4=all((P[key]%4==0).all() for key in P)
    okN=True; okpar=True
    for i in range(1,k):
        for l in range(1,k):
            if i==l: continue
            for a in range(4):
                for b in range(4):
                    ca=[1-2*(a&1),1-2*(a>>1),(1-2*(a&1))*(1-2*(a>>1))]; cb=[1-2*(b&1),1-2*(b>>1),(1-2*(b&1))*(1-2*(b>>1))]
                    val=m+sum(P[(x,y)][i,l]//4*ca[x]*cb[y] for (x,y) in P)
                    okN&=(val%4==0) and val//4==int(((M[i]==a)&(M[l]==b)).sum())
            # exactly one of p12(i,l), p12(l,i) odd
            okpar&=((P[(0,1)][i,l]//4+P[(0,1)][l,i]//4)%2==1)
    ok3=True
    for i,l,q in itertools.permutations(range(1,k),3):
        S=int((H[0][i]*H[1][l]*H[2][q]).sum())
        ok3&=(S%4==0) and ((S//4)%2==(1+P[(0,1)][i,l]//4+P[(0,2)][i,q]//4+P[(1,2)][l,q]//4)%2)
        T=int((H[0][i]*H[0][l]*H[0][q]).sum()); ok3&=(T%8==(4*m)%8)
    print(name,"rows",k,"n",n,": difference property",ok_gh,"; P divisible by 4",div4,"; table formula",okN,"; tournament parity",okpar,"; triple sums mod 8",ok3)
check(np.array(json.load(open("gh12.json")),dtype=np.int64),"GH(12)")
for f in ("r20_a.txt","r20_b.txt"):
    check(np.array([[int(x) for x in ln.split()] for ln in open(f) if ln.strip()],dtype=np.int64),f)
