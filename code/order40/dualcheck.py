# Dual condition on the 5-row arrays of kstd (two type-B systems): for line classes Lbar_(y,j) and g Lbar_(y',j'),
# the number of common point classes among the 5 levels is  sum_i |D_i(y,j) ∩ g D_i(y',j')|  and must be <= 4.
import sys, collections
case=sys.argv[1]; fn=sys.argv[2]
if case=='d10':
    def mul(a,b):
        r,f,r2,f2=a%5,a//5,b%5,b//5
        return (r+(5-r2 if f else r2))%5+5*((f+f2)%2)
else:
    def mul(a,b): return (a+b)%10
N=10
M=[[mul(a,b) for b in range(N)] for a in range(N)]
ID=0
INV=[next(b for b in range(N) if M[a][b]==ID) for a in range(N)]
nrow=None; ok=0; tot=0; worst=collections.Counter()
for l in open(fn):
    if not l.startswith('SOL check=1'): continue
    rows=[r.strip() for r in l.split('|')[1:]]
    tot+=1
    D={}
    for y in range(2):
        for j in range(5):
            D[(y,j)]=[set(h for h in range(N) if r[y*10+h]==str(j)) for r in rows]
    mx=0
    for a in D:
        for b in D:
            for g in range(N):
                c=sum(1 for i in range(len(rows)) for k in D[a][i] if M[INV[g]][k] in D[b][i])
                if a==b and g==ID: continue
                mx=max(mx,c)
    worst[mx]+=1
    if mx<=4: ok+=1
print("arrays",tot,"passing the dual condition",ok,"histogram of the largest coefficient",dict(worst))
