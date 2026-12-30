# Three rows (0, q, q') of a GH(20; EA(4)) have a 4x4 type table N(a,b) = #{j : q_j = a, q'_j = b} with all row sums,
# column sums and "symbol" sums (a xor b = c) equal to 5.  Lifting to Z_2^2 x Z_5 needs b_j, c_j in Z_5 with
# b bijective on every row class, c bijective on every column class, c - b bijective on every symbol class.
# This program enumerates all tables and looks for a lift of each.
import itertools, sys
comp=[c for c in itertools.product(range(6),repeat=4) if sum(c)==5]
tables=[]
for r0 in comp:
    for r1 in comp:
        for r2 in comp:
            r3=tuple(5-r0[b]-r1[b]-r2[b] for b in range(4))
            if min(r3)<0 or sum(r3)!=5: continue
            N=(r0,r1,r2,r3)
            if all(sum(N[a][a^c] for a in range(4))==5 for c in range(4)): tables.append(N)
print("type tables:",len(tables)); sys.stdout.flush()
pts=[(b,c) for b in range(5) for c in range(5)]
def lift(N):
    cols=[(a,b) for a in range(4) for b in range(4) for _ in range(N[a][b])]
    uB=[0]*4; uC=[0]*4; uD=[0]*4; nodes=[0]
    def rec(t,last):
        nodes[0]+=1
        if nodes[0]>200000: return None
        if t==20: return True
        a,b=cols[t]; s=a^b
        start=last+1 if t>0 and cols[t-1]==(a,b) else 0     # columns of one cell: increasing point index
        for k in range(start,25):
            be,ga=pts[k]; d=(ga-be)%5
            if uB[a]>>be&1 or uC[b]>>ga&1 or uD[s]>>d&1: continue
            uB[a]|=1<<be; uC[b]|=1<<ga; uD[s]|=1<<d
            r=rec(t+1,k)
            uB[a]^=1<<be; uC[b]^=1<<ga; uD[s]^=1<<d
            if r is not None and r: return True
            if r is None: return None
        return False
    return rec(0,-1)
res={True:0,False:0,None:0}; bad=[]
for N in tables:
    r=lift(N); res[r]+=1
    if r is not True and len(bad)<5: bad.append((N,r))
print("liftable:",res[True]," not liftable:",res[False]," undecided (node cap):",res[None]); print(bad)
