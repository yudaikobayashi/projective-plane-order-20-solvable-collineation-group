# check_orba.py — orba.txt の検算。
#  (1) 各行列が段 A の条件を全部満たす(別に書いた検査)。
#  (2) 乱数で行 2..9・列 2..9 を並べ替え、「行を辞書式に非増加、列を辞書式に非増加」に整列し直した行列(orba の順序条件を満たす)が
#      orba.txt に入っているか。(orba は順序条件を満たす行列を全部出すはず。)
#  (3) 転置して同じことをする(転置も段 A の条件を満たすので、整列すれば一覧に入っているはず)。
import random
random.seed(7)
mats=[]; cur=[]
for line in open('orba.txt'):
    line=line.strip()
    if not line:
        if cur: mats.append(tuple(map(tuple,cur))); cur=[]
    else: cur.append(list(map(int,line.split())))
S_set=set(mats)
def ipT(a,b):
    sa,sb=a<2,b<2
    return 24 if (sa and sb) else 32 if (sa or sb) else 30
def valid(m):
    for i in range(10):
        if sum(m[i])!=18 or sum(x*x for x in m[i])!=(44 if i<2 else 50): return False
        if m[i][0]+m[i][1]!=(2 if i<2 else 4): return False
        for k in range(i+1,10):
            if sum(x*y for x,y in zip(m[i],m[k]))!=ipT(i,k): return False
    t=list(zip(*m))
    for i in range(10):
        if sum(t[i])!=18 or sum(x*x for x in t[i])!=(44 if i<2 else 50): return False
        if t[i][0]+t[i][1]!=(2 if i<2 else 4): return False
        for k in range(i+1,10):
            if sum(x*y for x,y in zip(t[i],t[k]))!=ipT(i,k): return False
    return True
assert all(valid(m) for m in mats)
def resort(m):
    m=[list(r) for r in m]
    while True:
        rows=m[:2]+sorted(m[2:],reverse=True)
        cols=list(zip(*rows))
        cols=cols[:2]+sorted(cols[2:],reverse=True)
        new=[list(r) for r in zip(*cols)]
        if new==m: return tuple(map(tuple,m))
        m=new
miss=0; tests=0
for m in mats:
    for tr in (False,True):
        base=[list(r) for r in (zip(*m) if tr else m)]
        for _ in range(20):
            rp=[0,1]+random.sample(range(2,10),8); cp=[0,1]+random.sample(range(2,10),8)
            x=[[base[i][j] for j in cp] for i in rp]
            y=resort(x); tests+=1
            if y not in S_set: miss+=1
print('matrices',len(mats),'all valid; resort tests',tests,'missing',miss)
