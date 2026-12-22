# Generic transversal-spread counter + positive control on AG(3,4) (= PG(3,4) minus a plane), + cross-check of critt.c on samples.
import sys, itertools, random
sys.path.insert(0,'.')
def count_spreads(options, npts, classes, cap=10**7):
    # options: list of (mask, cls); choose one option per class in `classes`, masks partition the full target (union of all option masks)
    tgt=0
    for m,c in options: tgt|=m
    cnt=0
    def rec(L,cov,used):
        nonlocal cnt
        if cnt>=cap: return
        if len(used)==len(classes):
            if cov==tgt: cnt+=1
            return
        cp={}; ct={c:0 for c in classes if c not in used}
        for m,c in L:
            ct[c]+=1
            mm=m
            while mm:
                b=mm&-mm; cp[b]=cp.get(b,0)+1; mm^=b
        rem=tgt&~cov; best=None
        while rem:
            b=rem&-rem; rem^=b
            v=cp.get(b,0)
            if best is None or v<best[0]: best=(v,0,b)
        for c,v in ct.items():
            if v<best[0]: best=(v,1,c)
        if best[0]==0: return
        for m,c in L:
            if (best[1]==1 and c!=best[2]) or (best[1]==0 and not m&best[2]): continue
            rec([(m2,c2) for m2,c2 in L if not m2&m and c2!=c],cov|m,used|{c})
    rec([(m,c) for m,c in options if c in classes],0,frozenset())
    return cnt
if __name__=='__main__':
    # --- positive control: AG(3,4) ---
    # GF(4) = {0,1,2,3}, addition xor, multiplication table
    mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
    pts=list(itertools.product(range(4),repeat=3)); pid={p:i for i,p in enumerate(pts)}
    dirs=[]
    for v in pts:
        if v==(0,0,0): continue
        f=next(a for a in v if a); inv={1:1,2:3,3:2}[f]
        w=tuple(mul[inv][a] for a in v)
        if w not in dirs: dirs.append(w)
    assert len(dirs)==21
    lines=set()
    for di,d in enumerate(dirs):
        for p in pts:
            L=frozenset(pid[tuple(p[i]^mul[s][d[i]] for i in range(3))] for s in range(4))
            lines.add((L,di))
    assert len(lines)==336
    # a line of PG(2,4) at infinity: directions with first coordinate 0
    ell=[i for i,d in enumerate(dirs) if d[0]==0]; assert len(ell)==5
    classes=[i for i in range(21) if i not in ell]
    opts=[(sum(1<<x for x in L),c) for L,c in lines]
    n=count_spreads(opts,64,classes)
    print('AG(3,4): spreads of PG(3,4) through a fixed line (16 lines, one per direction off the line):',n,'(regular ones alone: 1152)')
    # spreads through the line that contain one fixed affine line (analogue of "through M_g")
    L0,c0=next((L,c) for L,c in lines if c==classes[0])
    m0=sum(1<<x for x in L0)
    n2=count_spreads([(m,c) for m,c in opts if c!=c0 and not m&m0],64,classes[1:])
    print('  ... containing one fixed affine line:',n2,'(= total/16 expected:',n/16,')')
    # --- cross-check critt.c on samples of raw_all.txt ---
    D={3,6,7,12,14}
    rows=[l.split() for l in open('raw_all.txt')]
    want=[int(a) for a in sys.argv[1:]]
    random.seed(1)
    for idx in want+random.sample(range(len(rows)),15):
        p=[int(a) for a in rows[idx]]; res=[]
        for g in range(21):
            if g in D: continue
            opts=[]
            for j in range(15):
                for t in range(21):
                    if t in D or t==g: continue
                    q=[(((a//3)+t)%21, a%3) for a in p[4*j:4*j+4]]
                    if any(x==g for x,k in q): continue
                    opts.append((sum(1<<(x*3+k) for x,k in q),t))
            tg=sum(1<<(x*3+k) for x in range(21) if x!=g for k in range(3))
            u=0
            for m,c in opts: u|=m
            res.append(count_spreads(opts,63,[t for t in range(21) if t not in D and t!=g]) if u==tg else 0)
        print('F#%d'%(idx+1),res)
