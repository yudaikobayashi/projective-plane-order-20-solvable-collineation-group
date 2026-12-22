# Expand the 2554 class reps under the 12 multipliers (psi acts trivially on a solution) -> all raw solutions; compare with naive famf branches.
import sys; sys.path.insert(0,'.')
from filt import *
def canon_block(B):
    imgs=[]; b=B
    for r in range(3): imgs.append(tuple(sorted(b))); b=frozenset(psi(p) for p in b)
    return min(imgs)
def canon(base): return frozenset(canon_block(B) for B in base)
reps=set()
for fn in ('famg_p0.txt','famg_p1.txt','famg_p2.txt'):
    for l in open(fn):
        if '|' in l: reps.add(canon(parse(l)))
raw=set()
units=[u for u in range(1,21) if u%3 and u%7]
orb_sizes={}
for s in reps:
    imgs={frozenset(canon_block(frozenset(((u*x)%21,k) for x,k in B)) for B in s) for u in units}
    orb_sizes[len(imgs)]=orb_sizes.get(len(imgs),0)+1
    raw|=imgs
print('reps',len(reps),'raw solutions',len(raw),'orbit sizes',orb_sizes)
# class count check: reps must be pairwise inequivalent? count classes
print('reps pairwise inequivalent:', sum(orb_sizes[k]*k for k in orb_sizes)==len(raw))
for fn in (sys.argv[1:] if __name__=='__main__' else []):
    nv=set(canon(parse(l)) for l in open(fn) if '|' in l)
    if not nv: print(fn,'empty'); continue
    # the first-level block: the block containing orbit of (1,0), common to all in the file
    common=set.intersection(*[set(s) for s in nv])
    fb=[b for b in common if any(p in ((1,0),(4,1),(16,2)) for p in b)]
    assert len(fb)==1
    mine={s for s in raw if fb[0] in s}
    print(fn,'naive',len(nv),'from classes',len(mine),'equal',nv==mine)

if __name__=='__main__':
    with open('raw_all.txt','w') as f:
        for s_ in sorted(sorted(b) for b in raw):
            pts=[]
            for B in s_:
                b=frozenset(B)
                for r in range(3):
                    pts+= [x*3+k for x,k in sorted(b)]; b=frozenset(psi(p) for p in b)
            f.write(' '.join(map(str,pts))+'\n')
