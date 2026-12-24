# conv50.py — convert the fat rows (row 1, row 2) of the order-50 computation (code/order50, model HQ, H = P x <z>) into 16 walks.
# walk of the line orbit q: G_q(s) = n_0 ∩ v^s L_q, a point (class r in 0..3, x in Z5) coded r*5+x.
# P-element (lam, v) in the cell (r, q)  <=>  G_q(-v) = (r, lam).
import sys
# inputs: rows1_a1.txt (gunzip rows1_a1.txt.gz; the output of `python hq_rows1.py 1` in code/order50) and ../order50/row2_a1_all.sol
rows1=open('rows1_a1.txt').read().split('\n')
def parse1(line):
    a=line.split('|'); cc=[int(x) for x in a[1].split()]
    cells=[[tuple(int(y) for y in t.split('.')) for t in c.split()] for c in a[2].split(';')]
    return a[0].strip(),cc,cells
def walks(cc,row1,row2):
    G=[[None]*5 for _ in range(16)]
    for eps,row in enumerate((row1,row2)):
        for j in range(8):
            for (h,lam) in row[j]:
                v=h%5; e=h%2
                for ep in range(2):
                    el=(ep-e)%2; r=2*eps+ep; q=2*j+el
                    assert G[q][(-v)%5] is None
                    G[q][(-v)%5]=r*5+lam
    assert all(x is not None for g in G for x in g)
    return G
def check(G,tw):
    # tw: twists of the 4 blocks (None = S-block), block b = walks 4b..4b+3
    # PO
    for t in (1,2):
        seen=set()
        for q in range(16):
            for s in range(5):
                a=G[q][s]; b=G[q][(s-t)%5]; k=(a//5,b//5,(a-b)%5)
                if k in seen: return 'PO'
                seen.add(k)
        if len(seen)!=80: return 'POcount'
    # pencils
    for b in range(4):
        if tw[b] is None:
            for s in range(5):
                if len(set(G[4*b+i][s]//5 for i in range(4)))!=4: return 'S'
        else:
            pts=set()
            for i in range(4):
                for s in range(5):
                    p=G[4*b+i][s]; pts.add((p//5)*5+(p%5+tw[b]*s)%5)
            if len(pts)!=20: return 'M%d'%b
    # (I): two different lines agree in at most one position
    for q in range(16):
        for q2 in range(16):
            for a in range(5):
                for bb in range(5):
                    if q==q2 and a==0 and bb==0: continue
                    n=sum(1 for s in range(5) if G[q][s]//5==G[q2][(s+a)%5]//5 and (G[q][s]-G[q2][(s+a)%5])%5==bb)
                    if n>1: return 'I'
    return 'ok'
if __name__=='__main__':
    out=open('ctrl50_walks.txt','w'); n=0; res={}
    for l in open('../order50/row2_a1_all.sol'):
        if not l.startswith('SOL'): continue
        a=l.split(); ln=int(a[1]); name,cc,row1=parse1(rows1[ln-1])
        row2=[[] for _ in range(8)]
        for t in a[2:]:
            j,rest=t.split(':'); h,lam=rest.split('.'); row2[int(j)].append((int(h),int(lam)))
        G=walks(cc,row1,row2)
        tws=None
        for sgn in (1,-1):
            tw=[None]+[(sgn*cc[2*b])%5 for b in range(1,4)]
            r=check(G,tw)
            res[(sgn,r)]=res.get((sgn,r),0)+1
            if r=='ok': tws=tw
        if tws is not None:
            out.write(' '.join(str(t) for t in tws[1:])+' | '+' '.join(str(x) for g in G for x in g)+'\n')
        n+=1
    print(n,res)
