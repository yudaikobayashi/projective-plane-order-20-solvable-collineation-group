# Check of the last steps of Theorem N1 (notes/n1.md, sections 3 and 4.2): Z10 with a_tau = 3.
import itertools, numpy as np
# (i) nonnegative integers with sum 5 and sum of squares 13: only permutations of (3,2,0,...,0)
def parts(n,m):
    if n==0: yield (); return
    for x in range(min(n,m),0,-1):
        for r in parts(n-x,x): yield (x,)+r
print("partitions of 5 with square sum 13:",[p for p in parts(5,5) if sum(x*x for x in p)==13])
# (ii) for every permutation sigma of 10 points without fixed points and 2-cycles (by cycle type),
#      G = 14 I + J - 12 (sigma + sigma^T) has a negative eigenvalue, so it is not a Gram matrix.
def types(n,m=3):
    if n==0: yield (); return
    for x in range(m,n+1):
        for r in types(n-x,x): yield (x,)+r
for t in types(10):
    S=np.zeros((10,10)); pos=0
    for L in t:
        for i in range(L): S[pos+i,pos+(i+1)%L]=1
        pos+=L
    G=14*np.eye(10)+np.ones((10,10))-12*(S+S.T)
    print("cycle type",t,"min eigenvalue of G = %.3f"%np.linalg.eigvalsh(G).min())
# (iii) elementary form: three vectors in {+-1}^15 with e1.e2 = e2.e3 = -11 force e1.e3 >= 7 (never 1 or -11)
#       (e1 and e3 each differ from e2 in 13 coordinates, so they agree in at least 11 coordinates)
print("min of e1.e3 given e1.e2 = e2.e3 = -11:", 15-2*4)
# (iv) H = Z5 x Z2^2, a = 3: no composition of 5 has square sum 21
print("partitions of 5 with square sum 21:",[p for p in parts(5,5) if sum(x*x for x in p)==21])
