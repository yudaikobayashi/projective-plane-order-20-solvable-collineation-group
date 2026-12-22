# Independent count of valid base blocks (options): 4 points in 4 distinct psi-orbits, taken mod psi, whose psi-orbit {B, psi B, psi^2 B}
# has 36 distinct mixed differences. Written directly from the definition (no orbit tables).
import itertools
def psi(p): return ((4*p[0])%21,(p[1]+1)%3)
pts=[(x,k) for x in range(1,21) for k in range(3)]
seen=set(); n=0
for B in itertools.combinations(pts,4):
    b1=frozenset(B); b2=frozenset(map(psi,b1)); b3=frozenset(map(psi,b2))
    key=min(tuple(sorted(b1)),tuple(sorted(b2)),tuple(sorted(b3)))
    if key in seen: continue
    seen.add(key)
    if (b1&b2) or (b1&b3) or (b2&b3): continue
    ds=set(); ok=True
    for b in (b1,b2,b3):
        for p in b:
            for q in b:
                if p!=q:
                    d=((q[0]-p[0])%21,p[1],q[1])
                    if d[0]==0 or d in ds: ok=False
                    ds.add(d)
    if ok: n+=1
print('valid base blocks (mod psi):',n)
