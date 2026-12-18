# |G| = 200, S = Z4 x Z2: exhaustive search for one line orbit (D_11, D_21) (rds3.exe, nl = 1; earlier rds2.exe). notes/order200.md §4.
# Group cases: P = Z25 (λ) / Z5^2 ((λ1, λ2), U1, U2). Restricted by Lemma 12.1: Ω is trivial on Z5^2 or inverts exactly one eigenline U_- (then U1 = U2 = U_-).
# The columns (E11, E21) are the pairs occurring in Elist200_Z4xZ2.txt (the 65536 solutions of the P-orbit stage), up to symmetry (left and right translations, Aut(S), swapping the sheets).
# Usage: python run200.py count | run. Resumable (run200.log).
import itertools, subprocess, sys, os, ctypes
try: ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass
from gen200 import Sel, sidx, sadd, Om, lams, lam, base
AUT = []
for i4 in [s for s in Sel if s[0] % 2 == 1]:
    for i2 in [(0, 1), (2, 1), (2, 0)]:
        f = {s: None for s in Sel}
        for a in range(4):
            for b in range(2):
                x = (0, 0)
                for _ in range(a): x = sadd(x, i4)
                for _ in range(b): x = sadd(x, i2)
                f[(a, b)] = x
        if len(set(f.values())) == 8: AUT.append(tuple(sidx[f[s]] for s in Sel))
assert len(AUT) == 8
TR = [tuple(sidx[sadd(Sel[t], Sel[x])] for x in range(8)) for t in range(8)]      # x → t + x
def permE(E, p):      # new E'(p(x)) = E(x)
    F = [0] * 8
    for x in range(8): F[p[x]] = E[x]
    return tuple(F)
us = [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)]
Us = [frozenset(((k * u[0]) % 5, (k * u[1]) % 5) for k in range(5)) for u in us]
GL5 = [A for A in itertools.product(range(5), repeat=4) if (A[0] * A[3] - A[1] * A[2]) % 5]
AU = {A: tuple(Us.index(frozenset(((A[0] * v[0] + A[1] * v[1]) % 5, (A[2] * v[0] + A[3] * v[1]) % 5) for v in Us[i])) for i in range(6)) for A in GL5}
def cases():
    out = []
    # Z25
    seen = set()
    for l in lams:
        key = min(tuple(lam(l, Sel[a[x]]) for x in range(8)) for a in AUT)
        if key in seen: continue
        seen.add(key)
        el = [(p, i) for p in range(25) for i in range(8)]
        mul = lambda x, y, l=l: ((x[0] + pow(7, lam(l, Sel[x[1]]), 25) * y[0]) % 25, sidx[sadd(Sel[x[1]], Sel[y[1]])])
        N = [(5 * u, w) for u in range(5) for w in Om]
        # symmetries: α (λ∘α = λ), swapping the sheets, left translations, right translations (all of S)
        stab = [a for a in AUT if all(lam(l, Sel[a[x]]) == lam(l, Sel[x]) for x in range(8))]
        out.append((f'Z25 λ={l}', el, mul, [N, N], stab, True, (range(8), range(8))))
    # Z5^2
    seen = set()
    for l1 in lams:
        for l2 in lams:
            d = lambda s, l1=l1, l2=l2: (pow(2, lam(l1, Sel[s]), 5), pow(2, lam(l2, Sel[s]), 5))
            inv1 = any(d(w)[0] == 4 for w in Om); inv2 = any(d(w)[1] == 4 for w in Om)
            if inv1 and inv2: continue                       # -I, or two inverted lines
            for i1 in range(6):
                for i2 in range(6):
                    if any(any(((d(w)[0] * v[0]) % 5, (d(w)[1] * v[1]) % 5) not in Us[i] for v in Us[i]) for w in Om for i in (i1, i2)): continue
                    if inv1 and not (i1 == i2 == 0): continue
                    if inv2 and not (i1 == i2 == 1): continue
                    # equivalence under (α, A, sheet swap): conjugate d∘α by A, move U by A
                    orb = set()
                    for a in AUT:
                        for A in GL5:
                            # those A with A diag(d(s)) A^-1 diagonal = d'(αs): A diagonal or anti-diagonal
                            if A[1] == 0 and A[2] == 0: sw = False
                            elif A[0] == 0 and A[3] == 0: sw = True
                            else: continue
                            dd = [None] * 8
                            for s in range(8): dd[a[s]] = d(s)[::-1] if sw else d(s)
                            for (j1, j2) in ((AU[A][i1], AU[A][i2]), (AU[A][i2], AU[A][i1])): orb.add((tuple(dd), j1, j2))
                    key = min(orb)
                    if key in seen: continue
                    seen.add(key)
                    el = [((a, b), i) for a in range(5) for b in range(5) for i in range(8)]
                    act = lambda s, v, d=d: (d(s)[0] * v[0] % 5, d(s)[1] * v[1] % 5)
                    mul = lambda x, y, act=act: (tuple((a + b) % 5 for a, b in zip(x[0], act(x[1], y[0]))), sidx[sadd(Sel[x[1]], Sel[y[1]])])
                    Ns = [[(v, w) for v in Us[i] for w in Om] for i in (i1, i2)]
                    me = (tuple(d(s) for s in range(8)), i1, i2)
                    stab = []; swap_ok = False
                    for a in AUT:
                        for A in GL5:
                            if A[1] == 0 and A[2] == 0: sw = False
                            elif A[0] == 0 and A[3] == 0: sw = True
                            else: continue
                            dd = [None] * 8
                            for s in range(8): dd[a[s]] = d(s)[::-1] if sw else d(s)
                            if tuple(dd) != me[0]: continue
                            if (AU[A][i1], AU[A][i2]) == (i1, i2): stab.append(a)
                            if (AU[A][i2], AU[A][i1]) == (i1, i2): stab.append(('swap', a))
                    rs = tuple([s for s in range(8) if all(act(s, v) in Us[i] for v in Us[i])] for i in (i1, i2))
                    out.append((f'Z5^2 λ={l1},{l2} U={us[i1]},{us[i2]}', el, mul, Ns, stab, False, rs))
    return out
def columns(stab, z25, rs):
    cols = set()
    for l in open('Elist200_Z4xZ2.txt'):
        E = tuple(map(int, l.split())); cols.add((E[0:8], E[16:24]))
    gens = [lambda c, t=t: (permE(c[0], TR[t]), permE(c[1], TR[t])) for t in (sidx[(1, 0)], sidx[(0, 1)])]
    gens += [lambda c, t=t: (permE(c[0], TR[t]), c[1]) for t in rs[0]] + [lambda c, t=t: (c[0], permE(c[1], TR[t])) for t in rs[1]]
    for a in stab:
        if isinstance(a, tuple) and a[0] == 'swap': gens.append(lambda c, a=a[1]: (permE(c[1], a), permE(c[0], a)))
        else: gens.append(lambda c, a=a: (permE(c[0], a), permE(c[1], a)))
    if z25: gens.append(lambda c: (c[1], c[0]))
    reps = []
    while cols:
        c0 = next(iter(cols)); orb = {c0}; fr = [c0]
        while fr:
            c = fr.pop()
            for gfun in gens:
                y = gfun(c)
                if y not in orb: orb.add(y); fr.append(y)
        assert orb <= cols or True
        cols -= orb; reps.append(max(o for o in orb if o[0][0] > 0) if any(o[0][0] > 0 for o in orb) else None)
    assert None not in reps
    return sorted(reps)
if __name__ == '__main__':
    mode = sys.argv[1]; cs = cases(); print('group cases:', len(cs)); sys.stdout.flush()
    done = {}
    if os.path.exists('run200.log'):
        for l in open('run200.log', encoding='utf-8'):
            k, r = l.rstrip('\n').split(' | '); done[k] = r
    tot = 0
    for name, el, mul, Ns, stab, z25, rs in cs:
        cols = columns(stab, z25, rs); tot += len(cols)
        if mode == 'count': print(name, ' symmetries', len(stab), ' columns', len(cols)); sys.stdout.flush(); continue
        if all(f'{name} C{ci}' in done for ci in range(len(cols))): continue
        b = base(el, mul, Ns); os.makedirs('rds_in', exist_ok=True)
        for ci, (E11, E21) in enumerate(cols):
            key = f'{name} C{ci}'
            if key in done: continue
            open('rds_in/c200.txt', 'w').write(b + '1\n' + ' '.join(map(str, E11)) + '\n' + ' '.join(map(str, E21)) + '\n')
            r = subprocess.run(['./rds3.exe', 'rds_in/c200.txt', '1'], capture_output=True, text=True, creationflags=(0x40 if os.name == 'nt' else 0)).stdout.strip().split('\n')
            with open('run200.log', 'a', encoding='utf-8') as f: f.write(key + ' | ' + r[-1] + (' ; E11 ' + str(E11) + ' E21 ' + str(E21) + ' ; ' + r[0] if 'solutions 0 ' not in r[-1] else '') + '\n')
        print(name, 'done'); sys.stdout.flush()
    print('inputs in total', tot)
    if mode == 'run':
        ls = [l for l in open('run200.log', encoding='utf-8')]
        print('all', len(ls), 'lines; with at least one solution:', sum(' | solutions 0 ' not in l for l in ls))
