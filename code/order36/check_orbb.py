# check_orbb.py — orbb.txt の検算。
#  (1) 各 (S, D) が段 B の条件を全部満たす(別に書いた検査、行と列の両方)。
#  (2) 乱数で行 2..9・列 2..9 の並べ替え、転置、符号(行 0,1 の入れ替え + D → -D、列 0,1 の入れ替え + D → -D)を掛け、
#      S を orba の順序に整列し直した (S', D') が orbb.txt に入っているか。
import random
random.seed(11)
recs=[]; cur=None
for line in open('orbb.txt'):
    if line.startswith('S'): cur=[]; recs.append(cur)
    elif line.strip():
        l,r=line.split('|'); cur.append((tuple(map(int,l.split())),tuple(map(int,r.split()))))
def key(rec): return (tuple(r[0] for r in rec),tuple(r[1] for r in rec))
allset=set(key(r) for r in recs)
def validD(S,D):
    for M_,S_ in ((D,S),(list(zip(*D)),list(zip(*S)))):
        for i in range(10):
            if sum(M_[i])!=0: return False
            if sum(x*x for x in M_[i])!=(8 if i<2 else 18): return False
            if M_[i][0]!=M_[i][1]: return False
            if any((d-c)%2 or abs(d)>c for d,c in zip(M_[i],S_[i])): return False
            for k in range(i+1,10):
                if sum(x*y for x,y in zip(M_[i],M_[k]))!=(8 if (i,k)==(0,1) else -2): return False
    return True
assert all(validD(*key(r)) for r in recs)
def resort(S,D):
    # (c, d) の組を並べ替える。S の辞書式順(orba と同じ)で整列し、S が同じ行・列どうしの順は D で決めない(全部試す代わりに、D の順も付けて整列)
    m=[[ (S[i][j],D[i][j]) for j in range(10)] for i in range(10)]
    def srow(r): return tuple(x[0] for x in r)
    while True:
        rows=m[:2]+sorted(m[2:],key=srow,reverse=True)
        cols=list(zip(*rows))
        cols=cols[:2]+sorted(cols[2:],key=srow,reverse=True)
        new=[list(r) for r in zip(*cols)]
        if [[x[0] for x in r] for r in new]==[[x[0] for x in r] for r in m]: m=new; break
        m=new
    return tuple(tuple(x[0] for x in r) for r in m), tuple(tuple(x[1] for x in r) for r in m)
Ss=set(k[0] for k in allset)
tests=0; miss=0; missS=0
for rec in random.sample(recs,2000):
    S,D=key(rec)
    for _ in range(5):
        S2=[list(r) for r in S]; D2=[list(r) for r in D]
        if random.random()<0.5: S2=[list(r) for r in zip(*S2)]; D2=[list(r) for r in zip(*D2)]
        if random.random()<0.5: S2[0],S2[1]=S2[1],S2[0]; D2[0],D2[1]=D2[1],D2[0]; D2=[[-x for x in r] for r in D2]
        if random.random()<0.5:
            for r in S2: r[0],r[1]=r[1],r[0]
            for r in D2: r[0],r[1]=r[1],r[0]
            D2=[[-x for x in r] for r in D2]
        rp=[0,1]+random.sample(range(2,10),8); cp=[0,1]+random.sample(range(2,10),8)
        S3=[[S2[i][j] for j in cp] for i in rp]; D3=[[D2[i][j] for j in cp] for i in rp]
        S4,D4=resort(S3,D3); tests+=1
        if S4 not in Ss: missS+=1
        elif (S4,D4) not in allset: miss+=1
print('records',len(recs),'all valid; tests',tests,'S not in list',missS,'(S,D) missing',miss)
