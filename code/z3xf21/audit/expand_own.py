# audit: own expansion of the famg representatives (5 orbit-rep blocks per line) to all solutions; own verification of problem F
import sys,glob,math
R='../subplane/'   # run from code/z3xf21/audit
def psi(p): return (4*p[0]%21,(p[1]+1)%3)
units=[u for u in range(1,21) if math.gcd(u,21)==1]
sols=set(); nrep=0
for fn in ('famg_p0.txt','famg_p1.txt','famg_p2.txt'):
    for l in open(R+fn):
        if '|' not in l: continue
        nrep+=1
        base=[frozenset((int(s.split('.')[0]),int(s.split('.')[1])) for s in part.split()) for part in l.split('|') if part.strip()]
        assert len(base)==5 and all(len(b)==4 for b in base)
        blocks=set()
        for b in base:
            for r in range(3):
                blocks.add(b); b=frozenset(psi(p) for p in b)
        assert len(blocks)==15
        # verify problem F from the definition
        pts=[p for b in blocks for p in b]; assert len(set(pts))==60 and all(x!=0 for x,k in pts)
        ds=set()
        for b in blocks:
            for p in b:
                for q in b:
                    if p!=q:
                        d=((q[0]-p[0])%21,p[1],q[1]); assert d[0]!=0 and d not in ds; ds.add(d)
        assert len(ds)==180
        for u in units:
            sols.add(frozenset(frozenset((x*u%21,k) for x,k in b) for b in blocks))
print('reps',nrep,'solutions',len(sols))
# closed under row shift k->k+1 ? (symmetry not used by famg)
print('closed under k->k+1:', all(frozenset(frozenset((x,(k+1)%3) for x,k in b) for b in s) in sols for s in sols))
with open('raw_own.txt','w') as f:
    for s in sorted(sorted(sorted(b) for b in s) for s in sols):
        f.write(' '.join(str(x*3+k) for b in s for x,k in b)+'\n')
