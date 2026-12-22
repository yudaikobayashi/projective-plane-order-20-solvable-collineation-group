# Filter for free designs F (problem F solutions). See LOG.md.
import sys, itertools
def psi(p): return ((4*p[0])%21, (p[1]+1)%3)
def bit(p): return 1 << (p[0]*3+p[1])
def shift(B,t): return frozenset(((x+t)%21,k) for x,k in B)
def mask(B):
    m=0
    for p in B: m|=bit(p)
    return m
ALL = sum(bit((x,k)) for x in range(1,21) for k in range(3))
def col(g): return sum(bit((g,k)) for k in range(3))
def parse(line):
    bl=[]
    for part in line.split('|'):
        part=part.split()
        if len(part)==4: bl.append(frozenset((int(s.split('.')[0]),int(s.split('.')[1])) for s in part))
    return bl
def check_F(base):
    # verify problem F: 15 blocks partition, 180 mixed differences distinct
    C=[]
    for B in base:
        b=B
        for r in range(3): C.append(b); b=frozenset(psi(p) for p in b)
    assert sum(mask(b) for b in C)==ALL
    ds=set()
    for b in C:
        for p in b:
            for q in b:
                if p!=q:
                    d=((q[0]-p[0])%21,p[1],q[1]); assert d[0]!=0 and d not in ds; ds.add(d)
    assert len(ds)==180
    return C
def SX(base, Dp):
    # psi-equivariant shifts t_j in U, distinct psi-orbits, blocks C_j+t_j partition (Z21\0)xZ3
    U=[t for t in range(1,21) if t not in Dp]
    res=[]
    def orbmask(B,t):
        b=shift(B,t); m=0
        for r in range(3):
            if any(x==0 for x,k in b): return None
            mm=mask(b)
            if m&mm: return None
            m|=mm; b=frozenset(psi(p) for p in b)
        return m
    opts=[[(t,orbmask(B,t)) for t in U if orbmask(B,t) is not None] for B in base]
    def rec(i,used,m,ch):
        if i==5:
            res.append(tuple(ch)); return
        for t,mm in opts[i]:
            if mm&m: continue
            to={t,4*t%21,16*t%21}
            if to&used: continue
            rec(i+1,used|to,m|mm,ch+[t])
    rec(0,set(),0,[])
    return res
if __name__=='__main__':
    D=frozenset({3,6,7,12,14}); Dm=frozenset((-x)%21 for x in D)
    n=0; surv=0; seen=set()
    for fn in sys.argv[1:]:
        for line in open(fn):
            if '|' not in line: continue
            base=parse(line); key=frozenset(base)
            if key in seen: continue
            seen.add(key)
            C=check_F(base); n+=1
            for name,Dp in (('D',D),('-D',Dm)):
                r=SX(base,Dp)
                if r:
                    surv+=1; print('SURV',name,r,line.strip()); sys.stdout.flush()
    print('checked',n,'F; survivors (F,D\') pairs with S_X:',surv)
