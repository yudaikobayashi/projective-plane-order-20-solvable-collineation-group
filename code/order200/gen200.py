# |G| = 200, S = Z4 x Z2 (element (a, b), index 2a + b), Ω = {(0,0),(2,0),(0,1),(2,1)}. Writes inputs for rds2.exe and estimates tree sizes.
# Also imported by run200.py (Sel, sidx, sadd, Om, lams, lam, base).
# P = Z25: λ(a, b) = x a + 2 y b (mod 4), acting as 7^λ. P = Z5^2: (λ1, λ2), acting as diag(2^λ1, 2^λ2). N_i = U_i Ω.
import itertools, subprocess, sys, random, os
Sel = [(a, b) for a in range(4) for b in range(2)]; sidx = {s: i for i, s in enumerate(Sel)}
sadd = lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 2)
Om = [sidx[s] for s in [(0, 0), (2, 0), (0, 1), (2, 1)]]
lams = [(x, y) for x in range(4) for y in range(2)]; lam = lambda l, s: (l[0] * s[0] + 2 * l[1] * s[1]) % 4
def groups():
    out = []
    for l in lams:
        el = [(p, i) for p in range(25) for i in range(8)]
        mul = lambda x, y, l=l: ((x[0] + pow(7, lam(l, Sel[x[1]]), 25) * y[0]) % 25, sidx[sadd(Sel[x[1]], Sel[y[1]])])
        N = [(5 * u, w) for u in range(5) for w in Om]
        out.append((f'Z25 λ={l}', el, mul, [N, N]))
    us = [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)]
    for l1 in lams:
        for l2 in lams:
            if l1 > l2: continue
            el = [((a, b), i) for a in range(5) for b in range(5) for i in range(8)]
            act = lambda s, v, l1=l1, l2=l2: (pow(2, lam(l1, Sel[s]), 5) * v[0] % 5, pow(2, lam(l2, Sel[s]), 5) * v[1] % 5)
            mul = lambda x, y, act=act: (tuple((a + b) % 5 for a, b in zip(x[0], act(x[1], y[0]))), sidx[sadd(Sel[x[1]], Sel[y[1]])])
            Us = [[((k * u[0]) % 5, (k * u[1]) % 5) for k in range(5)] for u in us]
            ok = [i for i, u in enumerate(us) if all(act(w, u) in Us[i] for w in Om)]
            for i1 in ok:
                for i2 in ok:
                    out.append((f'Z5^2 λ={l1},{l2} U={us[i1]},{us[i2]}', el, mul, [[(v, w) for v in Us[i] for w in Om] for i in (i1, i2)]))
    return out
def base(el, mul, Ns):
    idx = {e: i for i, e in enumerate(el)}
    s = f'{len(el)} 20\n' + '\n'.join(' '.join(str(idx[mul(a, b)]) for b in el) for a in el) + '\n'
    for N in Ns: s += ' '.join(str(idx[x]) for x in N) + '\n'
    return s + '8\n' + ' '.join(str(e[1]) for e in el) + '\n'
def shiftE(E, s):      # (sE)(x) = E(s^{-1} x)
    F = [0] * 8
    for x in range(8): F[sidx[sadd(Sel[s], Sel[x])]] = E[x]
    return F
if __name__ == '__main__':
    Es = [tuple(map(int, l.split())) for l in open('Elist200_Z4xZ2.txt')]
    rng = random.Random(1); gs = groups(); print('groups x (U1, U2):', len(gs), ' E:', len(Es)); sys.stdout.flush()
    os.makedirs('rds_in', exist_ok=True)
    for name, el, mul, Ns in gs:
        b = base(el, mul, Ns); res = []
        for E in rng.sample(Es, 3):
            E11, E12, E21, E22 = E[0:8], E[8:16], E[16:24], E[24:32]
            s = next(x for x in range(8) if E11[x] > 0); inv = sidx[((-Sel[s][0]) % 4, Sel[s][1])]
            l1 = (shiftE(E11, inv), shiftE(E21, inv))
            open('rds_in/c200.txt', 'w').write(b + '1\n' + ' '.join(map(str, l1[0])) + '\n' + ' '.join(map(str, l1[1])) + '\n')
            r = subprocess.run(['./rds2.exe', 'rds_in/c200.txt', '0', '300'], capture_output=True, text=True).stdout.strip().split('\n')[-1]
            res.append(r.split('(probes')[0].replace('estimated nodes (line 1) ', ''))
        print(name, '|', ' / '.join(res)); sys.stdout.flush()
