import sys; sys.path.insert(0,'.')
import filt, itertools
lines=[l for fn in ('famd_p0.txt','famd_p1.txt','famd_p2.txt') for l in open(fn) if '|' in l]
print(len(lines))
def SX0(base):
    res=[]
    def om(B,t):
        b=filt.shift(B,t); m=0
        for r in range(3):
            if any(x==0 for x,k in b): return None
            mm=filt.mask(b)
            if m&mm: return None
            m|=mm; b=frozenset(filt.psi(p) for p in b)
        return m
    opts=[[(t,om(B,t)) for t in range(21) if om(B,t) is not None] for B in base]
    for ch in itertools.product(*opts):
        m=0; ok=True
        for t,mm in ch:
            if m&mm: ok=False;break
            m|=mm
        if ok: res.append(tuple(t for t,_ in ch))
    return res
tot=0
for l in lines[:40]:
    base=filt.parse(l); r=SX0(base); assert (0,0,0,0,0) in r; tot+=len(r)-1
    for Dp in (frozenset({3,6,7,12,14}),frozenset({18,15,14,9,7})):
        good=[c for c in r if all(t!=0 and t not in Dp for t in c) and len({o for t in c for o in (t,4*t%21,16*t%21)})==15]
        assert sorted(good)==sorted(filt.SX(base,Dp))
print('unit test ok; nonidentity psi-equivariant re-partitions over 40 F:',tot)
