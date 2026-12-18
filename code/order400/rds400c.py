# S = Z4 x Z4, W = Omega: all E with E^{-1}E = 20 + 25 S - 5 W, divided by translations, saved to Elist.txt (the computation of rds400.py, written again).
import itertools, numpy as np
el = [(a, b) for a in range(4) for b in range(4)]; idx = {e: i for i, e in enumerate(el)}
add = lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 4)
W = [idx[(a, b)] for a in (0, 2) for b in (0, 2)]
cos = [[idx[add(el[w], r)] for w in W] for r in [(0, 0), (0, 1), (1, 0), (1, 1)]]
comps = np.array([c for c in itertools.product(range(6), repeat=4) if sum(c) == 5])
tgt = np.array([40 if g == 0 else (20 if g in W else 25) for g in range(16)])
R = np.array([[idx[add(el[x], el[g])] for x in range(16)] for g in range(16)])
m = len(comps); sols = []
i2, i3 = np.meshgrid(np.arange(m), np.arange(m), indexing='ij')
A = np.zeros((m * m, 16), dtype=np.int64); A[:, cos[2]] = comps[i2.ravel()]; A[:, cos[3]] = comps[i3.ravel()]
for c0 in comps:
    for c1 in comps:
        E = A.copy(); E[:, cos[0]] = c0; E[:, cos[1]] = c1
        E = E[(E * E).sum(1) == 40]
        for g in range(1, 16):
            if len(E) == 0: break
            E = E[(E * E[:, R[g]]).sum(1) == tgt[g]]
        sols += [tuple(x) for x in E.tolist()]
print('number of E', len(sols))
S = set(sols); reps = []
while S:
    e = next(iter(S)); orb = {tuple(e[R[g][x]] for x in range(16)) for g in range(16)}
    S -= orb; reps.append(max(orb))
print('classes under translation', len(reps), ' value patterns', sorted({tuple(sorted(r)) for r in reps}))
open('Elist.txt', 'w').write('\n'.join(' '.join(map(str, r)) for r in sorted(reps)) + '\n')
