# verify_complete.py <group table file> <COMPLETE*.txt ...> : checks every stored matrix from the definition (independent of the Rust program)
import sys
t=list(map(int,open(sys.argv[1]).read().split())); n=t[0]; M=[t[1+a*n:1+a*n+n] for a in range(n)]
inv=[next(b for b in range(n) if M[a][b]==0) for a in range(n)]; k=0
for fn in sys.argv[2:]:
    L=open(fn).read().split('\n'); i=0
    while i<len(L):
        if L[i].startswith('class'):
            R=[list(map(int,x.split())) for x in L[i+1:i+1+n]]; assert len(R)==n and all(len(r)==n for r in R)
            for a in range(n):
                for b in range(n):
                    if a!=b: assert sorted(M[inv[R[a][x]]][R[b][x]] for x in range(n))==list(range(n)),(L[i],a,b)
            k+=1; i+=n
        i+=1
print(k,'matrices with',n,'rows are difference matrices')
