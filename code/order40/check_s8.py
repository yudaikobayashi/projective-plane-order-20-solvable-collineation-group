# Independent count (character form, LOG.md sec.5) of the rows compatible with row 1 for the Z4xZ2 array.
# cell = (A,B,P,Q) in {+-1}^4 ; row 1: A=B=Q=1, P=+1 (columns 1-5), -1 (columns 6-10).
# expected (s8.cpp): 27,659,576 rows with first cell normalised (A=B=Q=1 there).
import itertools, collections
cells=list(itertools.product((1,-1),repeat=4))
dp=collections.Counter(); dp[(0,0,0,0,0,0,0)]=1
for j in range(10):
    Pp=1 if j<5 else -1
    nd=collections.Counter()
    for st,n in dp.items():
        for (A,B,P,Q) in cells:
            if j==0 and not (A==1 and B==1 and Q==1): continue
            k,e1,e2,e3,e4,e5,e6=st
            k+= (P==1)
            if k>5: continue
            e1+=A*(1+P)*(1+Pp)//4
            e2+=A*(1-P)*(1-Pp)//4
            e3+=B*(1+Q)//2
            e4+=B*(1-Q)//2
            e5+=A*B*(1+P*Q*Pp)//2
            e6+=A*B*(Pp-P*Q)//2
            nd[(k,e1,e2,e3,e4,e5,e6)]+=n
    dp=nd
print("rows compatible with row 1 (first cell normalised):",dp[(5,0,0,0,0,0,0)])
