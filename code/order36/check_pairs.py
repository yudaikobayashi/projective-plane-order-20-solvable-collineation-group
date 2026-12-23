# check_pairs.py — orbc2 の独立な検算(numpy、定義から直接)。
#   記録 rec の行 0 と行 k について、「自己条件を満たし、互いの条件と容量 (<= 3) を満たす (候補, m, n) の組」の個数を数える。
#   orbc2d を R0=0 NOSYM=1 PAIRROW=k で走らせたログの pairs と一致するはず。
#   使い方: python check_pairs.py <sgn> <rec> <k> <r>   (orbc2d を R0=r NOSYM=1 PAIRROW=k で走らせた pairs と比べる)
import sys, itertools, numpy as np
sgn=int(sys.argv[1]); rec=int(sys.argv[2]); kk=int(sys.argv[3])
mulb=[[0]*6 for _ in range(6)]
for a in range(6):
    for b in range(6):
        x,e,x2,e2=a%3,a//3,b%3,b//3
        mulb[a][b]=(e^e2)*3+(x+((3-x2) if (e and sgn<0) else x2))%3
invb=[next(b for b in range(6) if mulb[a][b]==0) for a in range(6)]
# 記録を読む
recs=[]; cur=None
for line in open('orbb_u.txt'):
    if line.startswith('S'): cur=[]; recs.append(cur)
    elif line.strip(): 
        l,r=line.split('|'); cur.append((list(map(int,l.split())),list(map(int,r.split()))))
R=recs[rec]
def ab(i):
    c,d=R[i]; return [(x+y)//2 for x,y in zip(c,d)],[(x-y)//2 for x,y in zip(c,d)]
def tables(cs):
    out=[]
    def rec_(j,t,rs):
        if j==10:
            if rs==[3,3,3]: out.append([row[:] for row in t])
            return
        c=cs[j]
        for x0 in range(c+1):
            for x1 in range(c-x0+1):
                x2=c-x0-x1
                if rs[0]+x0>3 or rs[1]+x1>3 or rs[2]+x2>3: continue
                t[0][j],t[1][j],t[2][j]=x0,x1,x2
                rec_(j+1,t,[rs[0]+x0,rs[1]+x1,rs[2]+x2])
        t[0][j]=t[1][j]=t[2][j]=0
    rec_(0,[[0]*10 for _ in range(3)],[0,0,0])
    return np.array(out,dtype=np.int16)  # (N,3,10)
def tau(i): return 1 if i==0 else 2 if i==1 else 0
def opts(i):
    if tau(i)==1: return [(None,n) for n in (3,4,5)]
    if tau(i)==2: return [(0,None)]
    return [(m,n) for m in range(3) for n in (3,4,5)]
def selfT(t,m,n):
    T=[]
    for u in range(6):
        v=18*(u==0)+6-2*(u==0)
        if t==0:
            d=mulb[m][invb[n]]
            v-= (u==d)+(u==invb[d])
        else:
            v-= 3*(u<3)-(u==0)
        T.append(v)
    return T
def pairT(t1,m1,n1,t2,m2,n2):
    T=[]
    for u in range(6):
        v=6-2*(u==0)
        for x in (m1,n1):
            for y in (m2,n2):
                if x is not None and y is not None and mulb[x][invb[y]]==u: v-=1
        if t1 and t2 and t1!=t2 and u>=3: v-=3
        T.append(v)
    return T
def cands(i):
    a,b=ab(i)
    TM=tables(a); TU=tables(b)
    # 全部の組 (N_M*N_U, 10, 6)
    out=[]
    for tm in TM:
        E=np.zeros((len(TU),10,6),dtype=np.int16)
        E[:,:,0:3]=tm.T[None,:,:]
        E[:,:,3:6]=np.transpose(TU,(0,2,1))
        out.append(E)
    E=np.concatenate(out)  # (N,10,6)
    # 自己 conv
    sc=np.stack([(E[:,:,[mulb[u][b] for b in range(6)]]*E).sum(axis=(1,2)) for u in range(6)],axis=1)
    res=[]
    for (m,n) in opts(i):
        T=np.array(selfT(tau(i),m,n))
        idx=np.where((sc==T).all(axis=1))[0]
        res.append(((m,n),idx))
    keep=sorted(set(np.concatenate([idx for _,idx in res]).tolist()))
    return E, res
rr=int(sys.argv[4]) if len(sys.argv)>4 else 0
E0,res0=cands(rr); Ek,resk=cands(kk)
u0=sorted(set(np.concatenate([i for _,i in res0]).tolist())); uk=sorted(set(np.concatenate([i for _,i in resk]).tolist()))
print('row',rr,'candidates:',len(u0),' row',kk,':',len(uk))
A=E0[u0].reshape(len(u0),60).astype(np.float32)
ok0={o:np.isin(np.array(u0),idx) for o,idx in res0}
okk={o:np.isin(np.array(uk),idx) for o,idx in resk}
B=Ek[uk]
total=0
for s_ in range(0,len(B),1000):
    Bc=B[s_:s_+1000]
    G=[ (Bc[:,:,[mulb[u][b] for b in range(6)]].reshape(len(Bc),60).astype(np.float32)@A.T).round().astype(np.int16) for u in range(6)]
    cap=None
    for o0,m0_ in ok0.items():
        for o_k,mk_ in okk.items():
            T=pairT(tau(kk),o_k[0],o_k[1],tau(rr),o0[0],o0[1])
            good=np.ones(G[0].shape,dtype=bool)
            for u in range(6): good&=(G[u]==T[u])
            good&=mk_[s_:s_+1000][:,None]; good&=m0_[None,:]
            if good.any():
                ii,jj=np.where(good)
                c=((Bc.reshape(len(Bc),60)[ii]+E0[u0].reshape(len(u0),60)[jj])<=3).all(axis=1)
                total+=int(c.sum())
print('pairs',total)
