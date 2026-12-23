# orbb.py — 段 B: 軌道行列 S (orba.txt) を M-軌道の水準に分ける。d_ij = a_ij - b_ij (a = |D_ij ∩ M|, b = |D_ij ∩ uM|)。
# 条件(LOG §4): d ≡ c (mod 2), |d| <= c, 行和 0, 列和 0, 行のノルム 18(行 0,1 は 8), 内積 -2(行 0 と 1 は 8),
#   d_i0 = d_i1(psi の条件)。列も同じ(d_0j = d_1j)。
import sys, itertools
from collections import Counter
mats=[]; cur=[]
for line in open('orba.txt'):
    line=line.strip()
    if not line:
        if cur: mats.append(cur); cur=[]
    else: cur.append(list(map(int,line.split())))
n=10
def rowcands(c, norm):
    out=[]
    def rec(j, v, s, q):
        if q>norm: return
        if j==n:
            if s==0 and q==norm: out.append(tuple(v))
            return
        if j==1:
            x=v[0]
            if abs(x)<=c[1] and (x-c[1])%2==0:
                v.append(x); rec(j+1,v,s+x,q+x*x); v.pop()
            return
        for x in range(-c[j], c[j]+1, 2):
            v.append(x); rec(j+1,v,s+x,q+x*x); v.pop()
    rec(0,[],0,0)
    return out
tot=0; surv=0
fo=open('orbb.txt','w')
stat=Counter()
for idx,S in enumerate(mats):
    # 行 0 = 行 1 = e
    c01=[min(S[0][j],S[1][j]) for j in range(n)]
    if any((S[0][j]-S[1][j])%2 for j in range(n)): stat['parity01']+=1; continue
    cands=[None]*n
    # e の候補: 行 0 と行 1 の両方の偶奇と上限
    e_c=[c01[j] for j in range(n)]
    if any((c01[j]-S[0][j])%2 for j in range(n)): stat['parity01b']+=1; continue
    E=rowcands(e_c,8)
    R=[rowcands(S[i],18) for i in range(2,n)]
    stat['rows0' if any(len(r)==0 for r in R) or not E else 'rowsok']+=1
    sols=[]
    def rec(i, rows, colsum, colsq):
        if i==n:
            D=[rows[0]]+rows
            # 列の条件
            cols=[tuple(D[r][j] for r in range(n)) for j in range(n)]
            for j in range(n):
                if sum(cols[j])!=0: return
                if sum(x*x for x in cols[j])!=(8 if j<2 else 18): return
            for j in range(n):
                for k in range(j+1,n):
                    ip=sum(x*y for x,y in zip(cols[j],cols[k]))
                    if ip!=(8 if (j,k)==(0,1) else -2): return
            sols.append(D)
            return
        for v in (E if i==1 else R[i-2]):
            ok=True
            for w in rows:
                if sum(x*y for x,y in zip(v,w))!=-2: ok=False;break
            if not ok: continue
            rec(i+1, rows+[v], None, None)
    rec(1,[],None,None)
    tot+=1
    if sols:
        surv+=1
        for D in sols:
            fo.write('S %d\n'%idx)
            for r in range(n): fo.write(' '.join(map(str,S[r]))+' | '+' '.join(map(str,D[r]))+'\n')
            fo.write('\n')
    stat['nsol']+=len(sols)
    if idx%100==0: print(idx, surv, stat, flush=True)
print('S total',len(mats),'with D:',surv, stat)
