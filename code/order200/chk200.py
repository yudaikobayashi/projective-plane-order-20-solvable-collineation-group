# Checks of run200.py: (1) group axioms, N_i, qmap; (2) the symmetries of the columns preserve the set of columns; (3) the number of inputs.
import random, itertools
import run200 as R
from run200 import *
cols = set()
for l in open('Elist200_Z4xZ2.txt'):
    E = tuple(map(int, l.split())); cols.add((E[0:8], E[16:24]))
random.seed(1); bad = 0
for name, el, mul, Ns, stab, z25, rs in cases():
    S = set(el); assert len(S) == 200
    idn = [e for e in el if all(mul(e, x) == x for x in el[:50])]; assert len(idn) == 1
    for _ in range(3000):
        a, b, c = random.choice(el), random.choice(el), random.choice(el)
        assert mul(mul(a, b), c) == mul(a, mul(b, c)) and mul(a, b) in S
        assert mul(a, b)[1] == sidx[sadd(Sel[a[1]], Sel[b[1]])]
    for N in Ns:
        Nset = set(N); assert len(Nset) == 20 and all(mul(a, b) in Nset for a in N for b in N)
        assert all((idn[0][0], w) in Nset for w in Om)
    # elements of order 5 of P have no fixed point off l: N_i ∩ P has order 5
    gens = [lambda c, t=t: (permE(c[0], TR[t]), permE(c[1], TR[t])) for t in (sidx[(1, 0)], sidx[(0, 1)])]
    gens += [lambda c, t=t: (permE(c[0], TR[t]), c[1]) for t in rs[0]] + [lambda c, t=t: (c[0], permE(c[1], TR[t])) for t in rs[1]]
    for a in stab:
        if isinstance(a, tuple) and a[0] == 'swap': gens.append(lambda c, a=a[1]: (permE(c[1], a), permE(c[0], a)))
        else: gens.append(lambda c, a=a: (permE(c[0], a), permE(c[1], a)))
    if z25: gens.append(lambda c: (c[1], c[0]))
    nb = sum(1 for gf in gens for c in cols if gf(c) not in cols)
    bad += nb
    print(name, 'generators', len(gens), 'rs', [len(r) for r in rs], 'times leaving the set of columns', nb)
print('total', bad)
