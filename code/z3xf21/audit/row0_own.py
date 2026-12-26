# audit: own enumeration of row 0 (x4-invariant difference partitions of Z21\{0} with one invariant block containing {7,14})
import itertools, sys
N=21; m=4
units=[a for a in range(1,N) if __import__('math').gcd(a,N)==1]
orbs=[]; seen=set()
for x in range(1,N):
    if x in seen: continue
    o=[x]; y=x*m%N
    while y!=x: o.append(y); y=y*m%N
    seen.update(o); orbs.append(tuple(o))
print('x4 orbits',orbs)
def diffs_ok(blocks):
    s=set()
    for B in blocks:
        for a in B:
            for b in B:
                if a!=b:
                    d=(a-b)%N
                    if d in s: return False
                    s.add(d)
    return len(s)==N-1
# invariant block: {7,14} + union of 3-orbits ; other blocks B with 4B != B, grouped in triples {B,4B,16B}
free=[o for o in orbs if len(o)==3]
res=set()
for r in range(0,len(free)+1):
  for comb in itertools.combinations(free,r):
    D0=frozenset([7,14]+[x for o in comb for x in o])
    ds=set(); ok=True
    for a in D0:
        for b in D0:
            if a!=b:
                d=(a-b)%N
                if d in ds: ok=False
                ds.add(d)
    if not ok: continue
    rest=sorted(set(range(1,N))-D0)
    # partition rest into blocks, x4-invariant partition with no invariant block; build by choosing block containing least element
    def rec(remaining, blocks, used):
        if not remaining:
            if len(used)==N-1: res.add(frozenset(blocks))
            return
        x=min(remaining)
        others=sorted(remaining-{x})
        for k in range(0,4):
            for extra in itertools.combinations(others,k):
                B=frozenset((x,)+extra)
                B2=frozenset(b*m%N for b in B); B3=frozenset(b*m%N for b in B2)
                if B&B2 or B&B3 or B2&B3: continue
                if not (B2<=remaining and B3<=remaining): continue
                nu=set(used); ok=True
                for BB in (B,B2,B3):
                    for a in BB:
                        for b in BB:
                            if a!=b:
                                d=(a-b)%N
                                if d in nu: ok=False
                                nu.add(d)
                if not ok: continue
                rec(remaining-B-B2-B3, blocks+[B,B2,B3], nu)
    rec(set(rest),[D0],ds)
print('partitions',len(res))
def mul(P,a): return frozenset(frozenset(x*a%N for x in B) for B in P)
cls=set()
for P in res: cls.add(min(tuple(sorted(tuple(sorted(B)) for B in mul(P,a))) for a in units))
print('classes',len(cls))
from collections import Counter
print(Counter(tuple(sorted(len(B) for B in P)) for P in [frozenset(frozenset(B) for B in c) for c in cls]))
print(Counter(len([B for B in c if 7 in B][0]) for c in cls))
# compare with zpsi's 32 rows
rows=[]
for l in open(sys.argv[1]):
    f=l.split()
    if f and f[0]=='ROW0':
        lab=list(map(int,f[2:])); d={}
        for x,j in enumerate(lab,1): d.setdefault(j,set()).add(x)
        P=frozenset(frozenset(B) for B in d.values())
        rows.append(min(tuple(sorted(tuple(sorted(B)) for B in mul(P,a))) for a in units))
print('zpsi rows',len(rows),len(set(rows)),'same set',set(rows)==cls)
# planar difference sets x4-invariant containing 7,14
