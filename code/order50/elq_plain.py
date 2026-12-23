# elq.py with plain depth-first search (no forward checking), natural row order -- for comparison with elq2.py
import numpy as np, time
from elq import *
def plain(S):
    nodes=[0]*(S.R+1); sols=[0]
    def dfs(d,chosen):
        nodes[d]+=1
        if d==S.R: sols[0]+=1; return
        k=S.order[d]; X=S.cand[k]
        for (i,x) in chosen:
            if len(X)==0: break
            A=np.einsum('a,qab->qb',x.astype(np.int32),S.Cm[i,k]); v=X.astype(np.int32)@A.T
            X=X[~v.any(axis=1)]
        for x in X:
            chosen.append((k,x)); dfs(d+1,chosen); chosen.pop()
    dfs(0,[])
    return nodes,sols[0]
if __name__=="__main__":
    tot=0
    for ln,line in enumerate(open("st1_all.txt")):
        v=list(map(int,line.split())); M=[v[4*i:4*i+4] for i in range(4)]
        G,supp=supp20(M); same=lambda i,k:i//2==k//2
        S=Stage2(G,supp,same,20,5,order=[0,2,4,6,1,3,5,7])
        nodes,ns=plain(S); tot+=ns
        print("structure",ln,v[4:],"nodes by depth",nodes,"max rows",max(d for d in range(9) if nodes[d]),"solutions",ns,flush=True)
    print("TOTAL solutions",tot)
