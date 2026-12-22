import sys; sys.path.insert(0,'.')
from filt import *
D=frozenset({3,6,7,12,14})
has0=set()
for fn in ('critt_d_0.txt','critt_d_1.txt','critt_d_2.txt'):
    for l in open(fn):
        if 'has0 1' in l: has0.add(int(l.split()[0][2:]))
n=0; hit=[]
for i,l in enumerate(open('raw_all.txt')):
    p=[int(a) for a in l.split()]
    base=[frozenset((a//3,a%3) for a in p[12*b:12*b+4]) for b in range(5)]
    r=SX(base,D)
    if r: n+=len(r); hit.append(i+1)
print('raw F with psi-equivariant S_X for D:',len(hit),'S_X total',n,'all inside critT has0 list:',set(hit)<=has0,'has0',len(has0))
