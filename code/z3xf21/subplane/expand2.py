# Compare naive famf (no symmetry, fixed order) on all first-level branches idx = r mod 557 with the expansion of the class reps.
import sys; sys.path.insert(0,'.')
from filt import *
from expand import raw, canon, canon_block
# replicate option order of famf.c/famg.c for blocks containing point orbit 0
porb={}; orep=[]
for x in range(1,21):
    for k in range(3):
        if (x,k) in porb: continue
        q=(x,k); o=len(orep); orep.append([])
        for r in range(3): porb[q]=o; orep[o].append(q); q=psi(q)
dorb={}; nd=0
for d in range(1,21):
    for k in range(3):
        for l in range(3):
            if (d,k,l) in dorb: continue
            t=(d,k,l)
            for r in range(3): dorb[t]=nd; t=(4*t[0]%21,(t[1]+1)%3,(t[2]+1)%3)
            nd+=1
first=[]
for b in range(1,20):
    for c in range(b+1,20):
        for d in range(c+1,20):
            for rr in range(27):
                p=[orep[0][0],orep[b][rr%3],orep[c][rr//3%3],orep[d][rr//9]]
                ds=set(); ok=True
                for i in range(4):
                    for j in range(4):
                        if i==j: continue
                        d0=(p[j][0]-p[i][0])%21
                        if d0==0: ok=False;break
                        e=dorb[(d0,p[i][1],p[j][1])]
                        if e in ds: ok=False;break
                        ds.add(e)
                    if not ok: break
                if ok: first.append(canon_block(frozenset(p)))
print('first-level options',len(first))
idx={b:i for i,b in enumerate(first)}
def fidx(s):
    for b in s:
        if b in idx: return idx[b]
    raise Exception('no first block')
byres={}
for s in raw: byres.setdefault(fidx(s)%557,set()).add(s)
for r in sys.argv[1:]:
    r=int(r); nv=set(canon(parse(l)) for l in open('naivem_%d.txt'%r) if '|' in l)
    print('residue',r,'naive',len(nv),'from classes',len(byres.get(r,set())),'equal',nv==byres.get(r,set()))
