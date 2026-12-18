# For each of the author's 28 cases, divide the columns by the symmetries checked here (left translations, right translations preserving U_i, the stabiliser in all of GL(2,5) x Aut(S) x swap)
# and check that every orbit contains one of the author's representatives (the output of columns() = the columns actually searched).
import sys, os
T2 = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))   # the author's folder (code/order200)
sys.path.insert(0, T2); cwd = os.getcwd(); os.chdir(T2)
import run200 as R
acs = [(c[0], R.columns(c[4], c[5], c[6])) for c in R.cases()]
os.chdir(cwd)
from cases_rev import S, sid, sadd, E0, OMEGA, AUT, GRP, mm, LINES, lid, movL, act, author_cases
cols = set()
for l in open('Elist_rev.txt'):
    E = tuple(map(int, l.split())); cols.add((E[0:8], E[16:24]))
def push(E, p):
    F = [0] * 8
    for x in range(8): F[p[x]] = E[x]
    return tuple(F)
TR = [tuple(sadd(t, x) for x in range(8)) for t in range(8)]
import re
lamA, alams, us, uL = author_cases()
allok = True
for name, reps in acs:
    t = list(map(int, re.findall(r'-?\d+', name.split('λ=')[1])))
    if name.startswith('Z25'):
        l = t[0:2]; lam = tuple(lamA(l, s) for s in range(8))
        gens = [lambda c, t=t: (push(c[0], TR[t]), push(c[1], TR[t])) for t in range(8)]
        gens += [lambda c, t=t: (push(c[0], TR[t]), c[1]) for t in range(8)] + [lambda c, t=t: (c[0], push(c[1], TR[t])) for t in range(8)]
        gens += [lambda c, a=a: (push(c[0], a), push(c[1], a)) for a in AUT if all(lam[a[s]] == lam[s] for s in range(8))]
        gens.append(lambda c: (c[1], c[0]))
    else:
        l1, l2, u1v, u2v = t[0:2], t[2:4], t[4:6], t[6:8]
        phi = tuple((pow(2, lamA(l1, s), 5), 0, 0, pow(2, lamA(l2, s), 5)) for s in range(8))
        u1, u2 = uL[us.index(tuple(u1v))], uL[us.index(tuple(u2v))]; t0 = (phi, u1, u2)
        gens = [lambda c, t=t: (push(c[0], TR[t]), push(c[1], TR[t])) for t in range(8)]
        gens += [lambda c, t=t: (push(c[0], TR[t]), c[1]) for t in range(8) if movL(phi[t], u1) == u1]
        gens += [lambda c, t=t: (c[0], push(c[1], TR[t])) for t in range(8) if movL(phi[t], u2) == u2]
        for g in GRP:
            if act(g, t0) != t0: continue
            C, al, sw = g
            gens.append((lambda c, a=al: (push(c[1], a), push(c[0], a))) if sw else (lambda c, a=al: (push(c[0], a), push(c[1], a))))
    rest = set(cols); norb = 0; miss = 0; Rset = set(map(tuple, reps))
    while rest:
        c0 = rest.pop(); orb = {c0}; fr = [c0]
        while fr:
            c = fr.pop()
            for gf in gens:
                y = gf(c)
                if y not in orb: orb.add(y); fr.append(y)
        rest -= orb; norb += 1
        if not (orb & Rset): miss += 1
    ok = miss == 0 and all(r in cols and r[0][E0] > 0 for r in Rset)
    allok &= ok
    print(f'{name}: orbits here {norb}, author representatives {len(reps)}, orbits without a representative {miss}', '' if ok else '  <- missing')
print('all covered' if allok else 'some missing')
