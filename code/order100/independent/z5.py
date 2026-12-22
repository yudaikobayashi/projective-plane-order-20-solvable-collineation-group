import itertools,cmath
z=cmath.exp(2j*cmath.pi/5)
from collections import defaultdict
d=defaultdict(set)
for a in itertools.product([1,-1],repeat=5):
    s=sum(a); v=abs(sum(a[k]*z**k for k in range(5)))**2; v2=abs(sum(a[k]*z**(2*k) for k in range(5)))**2
    d[abs(s)].add((round(v,6),round(v2,6)))
print(dict(d)); print(6+2*5**.5, 6-2*5**.5)
