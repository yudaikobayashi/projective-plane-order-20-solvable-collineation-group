# Stage 2: for (F, D', S_X) enumerate transversal spreads at l_0 = D' through the line-points R_g (g in U). See LOG.md section 5.
import sys; sys.path.insert(0,'.')
from filt import *
def stage2(base, Dp, tvec, useb=True):
    U=[t for t in range(1,21) if t not in Dp]
    C=[]; tj=[]
    for B,t in zip(base,tvec):
        b=B; tt=t
        for r in range(3): C.append(b); tj.append(tt); b=frozenset(psi(p) for p in b); tt=4*tt%21
    assert sorted(tj)==sorted(U)
    assert sum(mask(shift(C[j],tj[j])) for j in range(15))==ALL
    out={}
    for g in [0]+U:
        target=ALL & ~col(g)
        opts=[]
        for j in range(15):
            for t in [0]+U:
                if t==g: continue
                b=(t-tj[j])%21
                if useb and g!=0 and (b==0 or b==g): continue
                m=mask(shift(C[j],t))
                if m & col(g): continue
                assert not (m & col(0)) or True
                opts.append((m,j,t,b))
        # points x=0 column must be covered too (free points (0,k) are not on m_g): target includes column 0
        tgt=(target | col(0)) & ~col(g)
        opts=[o for o in opts]
        res=[]
        def rec(cov,usedt,usedb,ch):
            if cov==tgt: res.append(tuple(ch)); return
            # choose uncovered point with fewest options
            best=None
            rem=tgt&~cov
            low=rem&-rem
            cand=[o for o in opts if (o[0]&low) and not (o[0]&cov) and not (usedt>>o[2]&1) and (g==0 or not useb or not (usedb>>o[3]&1))]
            for o in cand:
                rec(cov|o[0],usedt|1<<o[2],usedb|1<<o[3],ch+[(o[1],o[2])])
        rec(0,0,0,[])
        if g==0: assert tuple(sorted((j,tj[j]) for j in range(15))) in [tuple(sorted(r)) for r in res], 'control failed'
        out[g]=res
    return C,tj,out
if __name__=='__main__':
    D=frozenset({3,6,7,12,14}); Dm=frozenset((-x)%21 for x in D)
    seen=set(); n=0; nsx=0
    for fn in sys.argv[1:]:
        for line in open(fn):
            if '|' not in line: continue
            base=parse(line); key=frozenset(base)
            if key in seen: continue
            seen.add(key); n+=1
            for name,Dp in (('D',D),('-D',Dm)):
                for tvec in SX(base,Dp):
                    nsx+=1
                    C,tj,out=stage2(base,Dp,tvec)
                    cnt={g:len(out[g]) for g in sorted(out)}
                    C,tj,out2=stage2(base,Dp,tvec,False)
                    print('   without the X_b condition:',{g:len(out2[g]) for g in sorted(out2)})
                    if any(cnt[g] for g in cnt if g): print('   STAGE2 SURVIVOR', line.strip())
                    print('F#%d %s t=%s spreads per g: %s'%(n,name,tvec,cnt)); sys.stdout.flush()
    print('F checked',n,'(F,D\',S_X) triples',nsx)
