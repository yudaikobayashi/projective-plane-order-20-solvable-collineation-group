# For each class representative build the group, divide the columns (E11, E21) by the symmetries and write the inputs inputs/*.txt of lift.exe. List in manifest.txt.
import json, os
from cases_rev import S, sid, sadd, E0, OMEGA, AUT, GL, GRP, mm, mv, inv, LINES, movL, act
cl = json.load(open('classes.json'))
cols = set()
for l in open('Elist_rev.txt'):
    E = tuple(map(int, l.split())); cols.add((E[0:8], E[16:24]))
print('columns', len(cols))
def push(E, p):     # E'(p[x]) = E(x)
    F = [0] * 8
    for x in range(8): F[p[x]] = E[x]
    return tuple(F)
TR = [tuple(sadd(t, x) for x in range(8)) for t in range(8)]
def orbits(gens):
    rest = set(cols); reps = []
    while rest:
        c0 = rest.pop(); orb = {c0}; fr = [c0]
        while fr:
            c = fr.pop()
            for gf in gens:
                y = gf(c)
                assert y in cols, 'a symmetry does not preserve the set of columns'
                if y not in orb: orb.add(y); fr.append(y)
        rest -= orb
        good = sorted(o for o in orb if o[0][E0] > 0)
        assert good
        reps.append((good[0], len(orb)))
    return reps
os.makedirs('inputs', exist_ok=True)
man = open('manifest.txt', 'w')
def write(name, el, mul, Ns, reps):
    idx = {e: i for i, e in enumerate(el)}
    tab = '\n'.join(' '.join(str(idx[mul(a, b)]) for b in el) for a in el)
    for N in Ns:
        Nset = set(N); assert len(Nset) == 20 and all(mul(a, b) in Nset for a in N for b in N)
    # group axioms (associativity for all triples)
    for a in el[::7]:
        for b in el:
            for c in el[::13]: assert mul(mul(a, b), c) == mul(a, mul(b, c))
    for ci, ((E11, E21), osz) in enumerate(reps):
        fn = f'inputs/{name}_C{ci}.txt'
        with open(fn, 'w') as f:
            f.write(f'200 20\n{tab}\n' + '\n'.join(' '.join(str(idx[x]) for x in N) for N in Ns) + '\n8\n' + ' '.join(str(e[1]) for e in el) + '\n' + ' '.join(map(str, E11)) + '\n' + ' '.join(map(str, E21)) + '\n')
        man.write(f'{name}_C{ci} | orbit {osz} | {E11} {E21}\n')
tot = 0
# Z25
for k, lam in enumerate(cl['z25']):
    el = [(p, s) for p in range(25) for s in range(8)]
    mul = lambda x, y, lam=lam: ((x[0] + pow(7, lam[x[1]], 25) * y[0]) % 25, sadd(x[1], y[1]))
    N = [(5 * u, w) for u in range(5) for w in OMEGA]
    gens = [lambda c, t=t: (push(c[0], TR[t]), push(c[1], TR[t])) for t in range(8)]
    gens += [lambda c, t=t: (push(c[0], TR[t]), c[1]) for t in range(8)] + [lambda c, t=t: (c[0], push(c[1], TR[t])) for t in range(8)]
    gens += [lambda c, a=a: (push(c[0], a), push(c[1], a)) for a in AUT if all(lam[a[s]] == lam[s] for s in range(8))]
    gens.append(lambda c: (c[1], c[0]))
    reps = orbits(gens); tot += len(reps)
    print(f'Z25 class{k} λ={lam} column representatives {len(reps)}')
    write(f'Z25_{k}', el, mul, [N, N], reps)
for k, (phi, u1, u2) in enumerate(cl['z5']):
    phi = [tuple(X) for X in phi]; t0 = (tuple(phi), u1, u2)
    el = [((a, b), s) for a in range(5) for b in range(5) for s in range(8)]
    mul = lambda x, y, phi=phi: (tuple((p + q) % 5 for p, q in zip(x[0], mv(phi[x[1]], y[0]))), sadd(x[1], y[1]))
    Ns = [[(v, w) for v in LINES[u] for w in OMEGA] for u in (u1, u2)]
    gens = [lambda c, t=t: (push(c[0], TR[t]), push(c[1], TR[t])) for t in range(8)]
    gens += [lambda c, t=t: (push(c[0], TR[t]), c[1]) for t in range(8) if movL(phi[t], u1) == u1]
    gens += [lambda c, t=t: (c[0], push(c[1], TR[t])) for t in range(8) if movL(phi[t], u2) == u2]
    nst = 0
    for g in GRP:
        if act(g, t0) != t0: continue
        nst += 1; C, al, sw = g
        if sw: gens.append(lambda c, a=al: (push(c[1], a), push(c[0], a)))
        else: gens.append(lambda c, a=al: (push(c[0], a), push(c[1], a)))
    reps = orbits(gens); tot += len(reps)
    print(f'Z5^2 class{k} φ(1,0)={phi[sid[(1,0)]]} φ(0,1)={phi[sid[(0,1)]]} U={sorted(LINES[u1])[1]},{sorted(LINES[u2])[1]} automorphisms {nst} column representatives {len(reps)}')
    write(f'Z5_{k}', el, mul, Ns, reps)
print('inputs in total', tot)
