# Stage 3 of the order-100 / Z4 / elation model (see m100b.py): for each (F, G) find (F', G').
import sys, time
import numpy as np
import m100b as M
from m100b import N, cells, IND, MTn, SELF, TS, lmul_vec, selfprod, signings, Glist, Frows, SG
NAME=M.NAME
rng=np.random.default_rng(999); Q1=rng.integers(-2**62,2**62,size=N,dtype=np.int64); Q2=rng.integers(-2**62,2**62,size=N,dtype=np.int64)
def Fprime_list(F):
    """all rows F' (4 full transversals) with F'^-1 F' = 40 + 20(Hbar - Om) and F^-1 F' = 20 Hbar"""
    with np.errstate(over="ignore"):
        hs=[lmul_vec(cells[F[j]],IND)@Q1+SELF@Q2 for j in range(4)]
        left=(hs[0][:,None]+hs[1][None,:]).ravel(); right=(hs[2][:,None]+hs[3][None,:]).ravel()
        need=(np.full(N,20,dtype=np.int64)@Q1+TS@Q2)-left
    order=np.argsort(right,kind="stable"); rs=right[order]
    lo=np.searchsorted(rs,need,"left"); hi=np.searchsorted(rs,need,"right"); cnt=hi-lo; nz=np.nonzero(cnt)[0]
    if len(nz)==0: return np.zeros((0,4),dtype=np.int64)
    la=np.repeat(nz,cnt[nz]); pos=np.concatenate([np.arange(lo[a],hi[a]) for a in nz]); ra=order[pos]
    rows=np.stack([la//1024,la%1024,ra//1024,ra%1024],axis=1)
    a=np.zeros((len(rows),N),dtype=np.int64); b=np.zeros((len(rows),N),dtype=np.int64)
    for j in range(4): a+=lmul_vec(cells[F[j]],IND)[rows[:,j]]; b+=SELF[rows[:,j]]
    return rows[(a==20).all(axis=1)&(b==TS[None,:]).all(axis=1)]
def Gvec(F,sig):
    """(4,20) array: the signed cells"""
    return np.stack([signings(F[j])[sig[j]] for j in range(4)])
def inv_mul(A,B):
    """sum_j A_j^-1 B_j for (4,20) arrays: coefficient at g = sum_j sum_u A_j[u] B_j[u g]"""
    out=np.zeros(N,dtype=np.int64)
    for j in range(4):
        for u in range(N):
            if A[j,u]: out+=A[j,u]*B[j,MTn[u]]
    return out
if __name__=="__main__":
    lo_=int(sys.argv[2]) if len(sys.argv)>2 else 0; hi_=int(sys.argv[3]) if len(sys.argv)>3 else len(Frows)
    t0=time.time(); sols=0; stat=[0,0,0,0]
    for n in range(lo_,min(hi_,len(Frows))):
        F=Frows[n]; L0=Glist(F)
        if len(L0)==0: print(n,F,"no signing",flush=True); continue
        G0=[Gvec(F,s) for s in L0]
        LF=Fprime_list(F); nF=len(LF); n1=n2=n3=0
        Find=IND[list(F)]
        for Fp in LF:
            Fpv=IND[list(Fp)]
            keep=[G for G in G0 if not inv_mul(Fpv,G).any()]            # F'^-1 G = 0
            if not keep: continue
            n1+=1
            Lp=Glist(tuple(int(x) for x in Fp),extra=(F,))                # G': F'^-1 G' = 0, G'^-1 G' = 40, F^-1 G' = 0
            if len(Lp)==0: continue
            n2+=1
            for s in Lp:
                Gp=Gvec(Fp,s)
                for G in keep:
                    if not inv_mul(G,Gp).any():
                        n3+=1; sols+=1; print("SOLUTION F",F,"F'",tuple(int(x) for x in Fp),flush=True)
        stat[0]+=nF; stat[1]+=n1; stat[2]+=n2; stat[3]+=n3
        print(n,F,"signings G",len(L0),"rows F'",nF,"with a compatible G",n1,"with G' too",n2,"full (F,G,F',G')",n3,"t %.0f"%(time.time()-t0),flush=True)
    print("DONE",NAME,"range",lo_,hi_,"totals: F'",stat[0],"G-compatible",stat[1],"G' exists",stat[2],"solutions",sols,flush=True)
