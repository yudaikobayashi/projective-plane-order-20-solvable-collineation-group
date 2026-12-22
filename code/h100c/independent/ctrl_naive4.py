# PG(2,4): naive enumeration of all two-row arrays (no normalisation) vs. closure of half2's solutions.
import itertools, os, ctypes
ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
H = os.path.dirname(os.path.abspath(__file__))
f = open(os.path.join(H,'ctrl','pg4.txt')).read().split()
N, n = int(f[0]), int(f[1]); tab = [[int(f[2+i*N+j]) for j in range(N)] for i in range(N)]; W = [int(x) for x in f[2+N*N:]]
inv = [next(y for y in range(N) if tab[x][y]==0) for x in range(N)]
cos = {}; k=0
for x in range(N):
    if x not in cos:
        for w in W: cos[tab[x][w]]=k
        k+=1
t=k; c=n*n//N
colopts=[]
for picks in itertools.product(range(N), repeat=t):
    if sorted(cos[p] for p in picks)!=list(range(t)): continue
    for rows in itertools.product(range(2), repeat=t):
        colopts.append((tuple(sorted(p for p,r in zip(picks,rows) if r==0)), tuple(sorted(p for p,r in zip(picks,rows) if r==1))))
colopts=sorted(set(colopts))
def ok(arr):
    for i in range(2):
        for i2 in range(2):
            coef=[0]*N
            for col in arr:
                for a in col[i]:
                    for b in col[i2]: coef[tab[inv[a]][b]]+=1
            want=[(n if (x==0 and i==i2) else 0) if x in W else 1 for x in range(N)]
            if coef!=want: return False
    return True
naive=set(arr for arr in itertools.product(colopts, repeat=c) if ok(arr))
clos=set()
for line in open(os.path.join(H,'ctrl','pg4.sols')):
    a,b=line.split('|'); a=eval(a); b=eval(b)
    cols=[(tuple(sorted(x)),tuple(sorted(y))) for x,y in zip(a,b)]
    for perm in itertools.permutations(range(c)):
        for gs in itertools.product(range(N), repeat=c):
            clos.add(tuple((tuple(sorted(tab[g][y] for y in cols[j][0])),tuple(sorted(tab[g][y] for y in cols[j][1]))) for j,g in zip(perm,gs)))
print("naive arrays", len(naive), "closure of half2 solutions", len(clos), "equal", naive==clos)
