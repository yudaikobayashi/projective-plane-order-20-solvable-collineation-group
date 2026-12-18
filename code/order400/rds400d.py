# |G| = 400, S = Z4 x Z4, W = Omega (result of rds400.py / rds400c.py): exhaustive search for D^{-1}D = 20 + G - N.
# G = P x| S: P = Z25 (phi: S -> <7>) or Z5^2 (phi = (lambda1, lambda2): S -> mu4^2, diagonal). phi up to Aut(S) (and swapping the coordinates).
# N = U Omega (U <= P of order 5, normalised by Omega). E (image of D in S): all 128 of Elist.txt (up to translation).
# Usage: python rds400d.py est  (estimate of the tree sizes)  /  python rds400d.py run (exhaustive search, resumable, rds400d.log)  /  python rds400d.py count
import itertools, subprocess, os, sys
try:
    import ctypes; ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass
Sel = [(a, b) for a in range(4) for b in range(4)]; sidx = {s: i for i, s in enumerate(Sel)}
sadd = lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 4)
Om = [sidx[(a, b)] for a in (0, 2) for b in (0, 2)]
Elist = [tuple(map(int, l.split())) for l in open('Elist.txt')]
AutS = [M for M in itertools.product(range(4), repeat=4) if (M[0] * M[3] - M[1] * M[2]) % 2]       # GL(2, Z4), 96 elements
aut = lambda M, s: ((M[0] * s[0] + M[1] * s[1]) % 4, (M[2] * s[0] + M[3] * s[1]) % 4)
assert len(AutS) == 96
R16 = [[sidx[sadd(Sel[x], Sel[g])] for x in range(16)] for g in range(16)]
def ecls(E): return max(tuple(E[R16[g][x]] for x in range(16)) for g in range(16))
Eidx = {E: i for i, E in enumerate(Elist)}
assert all(ecls(E) == E for E in Elist)
def Ealpha(E, M):      # class of E o alpha^{-1}: new E'(alpha(s)) = E(s)
    F = [0] * 16
    for s in Sel: F[sidx[aut(M, s)]] = E[sidx[s]]
    return Eidx[ecls(tuple(F))]
EA = {M: [Ealpha(E, M) for E in Elist] for M in AutS}
GL5 = [A for A in itertools.product(range(5), repeat=4) if (A[0] * A[3] - A[1] * A[2]) % 5]
def cases():
    out = []
    # linear functional lambda = (x, y): s -> x s0 + y s1 mod 4 (exponent in mu4). Representatives under Aut(S)
    lam = lambda l, s: (l[0] * s[0] + l[1] * s[1]) % 4
    Ls = list(itertools.product(range(4), repeat=2))
    def canon1(l): return min(tuple(lam(l, aut(M, s)) for s in Sel) for M in AutS)
    seen = {}
    for l in Ls: seen.setdefault(canon1(l), l)
    for l in seen.values():
        el = [(p, i) for p in range(25) for i in range(16)]
        mul = lambda x, y, l=l: ((x[0] + pow(7, lam(l, Sel[x[1]]), 25) * y[0]) % 25, sidx[sadd(Sel[x[1]], Sel[y[1]])])
        stab = [M for M in AutS if all(lam(l, aut(M, s)) == lam(l, s) for s in Sel)]
        left = set(range(len(Elist))); reps = []
        while left:
            e = min(left); orb = {e}; fr = [e]
            while fr:
                x = fr.pop()
                for M in stab:
                    y = EA[M][x]
                    if y not in orb: orb.add(y); fr.append(y)
            left -= orb; reps.append(e)
        out.append((f'Z25 λ={l}', el, mul, [(5 * u, w) for u in range(5) for w in Om], reps))
    def canon2(l1, l2):
        c = []
        for a, b in ((l1, l2), (l2, l1)):
            c.append(min(tuple((lam(a, aut(M, s)), lam(b, aut(M, s))) for s in Sel) for M in AutS))
        return min(c)
    seen = {}
    for l1 in Ls:
        for l2 in Ls: seen.setdefault(canon2(l1, l2), (l1, l2))
    for l1, l2 in seen.values():
        el = [((a, b), i) for a in range(5) for b in range(5) for i in range(16)]
        act = lambda s, v, l1=l1, l2=l2: (pow(2, lam(l1, Sel[s]), 5) * v[0] % 5, pow(2, lam(l2, Sel[s]), 5) * v[1] % 5)
        mul = lambda x, y, act=act: (tuple((a + b) % 5 for a, b in zip(x[0], act(x[1], y[0]))), sidx[sadd(Sel[x[1]], Sel[y[1]])])
        us = [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)]
        Us = [frozenset(((k * u[0]) % 5, (k * u[1]) % 5) for k in range(5)) for u in us]
        okU = [i for i, u in enumerate(us) if all(act(w, u) in Us[i] for w in Om)]
        dg = lambda s: (pow(2, lam(l1, s), 5), pow(2, lam(l2, s), 5))
        stab = []
        for M in AutS:
            for A in GL5:   # A diag(d(s)) = diag(d(α s)) A
                if all((A[0] * dg(s)[0] - dg(aut(M, s))[0] * A[0]) % 5 == 0 and (A[1] * dg(s)[1] - dg(aut(M, s))[0] * A[1]) % 5 == 0 and
                       (A[2] * dg(s)[0] - dg(aut(M, s))[1] * A[2]) % 5 == 0 and (A[3] * dg(s)[1] - dg(aut(M, s))[1] * A[3]) % 5 == 0 for s in ((0, 1), (1, 0))):
                    stab.append((M, A))
        AU = lambda A, i: Us.index(frozenset(((A[0] * v[0] + A[1] * v[1]) % 5, (A[2] * v[0] + A[3] * v[1]) % 5) for v in Us[i]))
        acts = {(tuple(AU(A, i) for i in range(6)), tuple(EA[M])) for M, A in stab}
        left = {(i, e) for i in okU for e in range(len(Elist))}; reps = {}
        while left:
            x0 = min(left); orb = {x0}; fr = [x0]
            while fr:
                i, e = fr.pop()
                for pu, pe in acts:
                    y = (pu[i], pe[e])
                    if y not in orb: orb.add(y); fr.append(y)
            left -= orb; reps.setdefault(x0[0], []).append(x0[1])
        for i, es in sorted(reps.items()):
            out.append((f'Z5^2 λ={l1},{l2} U=<{us[i]}>', el, mul, [(v, w) for v in Us[i] for w in Om], es))
    return out
def write(path, el, mul, N, E):
    idx = {e: i for i, e in enumerate(el)}
    with open(path, 'w') as f:
        f.write(f'{len(el)} {len(N)}\n' + ' '.join(str(idx[x]) for x in N) + '\n')
        for a in el: f.write(' '.join(str(idx[mul(a, b)]) for b in el) + '\n')
    return ' '.join(str(e[1]) for e in el)
if __name__ == '__main__':
    mode = sys.argv[1]; cs = cases(); print('cases (group x N):', len(cs), ' (group, N, E):', sum(len(c[4]) for c in cs)); sys.stdout.flush()
    done = {}
    if os.path.exists('rds400d.log'):
        for l in open('rds400d.log', encoding='utf-8'):
            k, r = l.rstrip('\n').split(' | '); done[k] = r
    os.makedirs('rds_in', exist_ok=True)
    for ci, (name, el, mul, N, Eids) in enumerate(cs):
        if mode == 'run' and all(f'{name} E{ei}' in done for ei in Eids): continue
        qm = write('rds_in/base.txt', el, mul, N, None); base = open('rds_in/base.txt').read()
        if mode == 'count': print(name, len(Eids)); continue
        for ei in Eids:
            E = Elist[ei]; key = f'{name} E{ei}'
            if mode == 'est':
                if ei != Eids[0]: continue
            elif key in done: continue
            open('rds_in/cur.txt', 'w').write(base + 'Q 16\n' + qm + '\n' + ' '.join(map(str, E)) + '\n')
            args = ['./rdsdfs.exe', 'rds_in/cur.txt', '0'] + (['300'] if mode == 'est' else [])
            r = subprocess.run(args, capture_output=True, text=True).stdout.strip().split('\n')[-1]
            if mode == 'est': print(key, '|', r[:60]); sys.stdout.flush()
            else:
                with open('rds400d.log', 'a', encoding='utf-8') as f: f.write(key + ' | ' + r + '\n')
        if mode == 'run': print(name, 'done'); sys.stdout.flush()
    if mode == 'run':
        ls = [l for l in open('rds400d.log', encoding='utf-8')]
        print('total', len(ls), '. with at least 1 solution:', sum(' | solutions 0 ' not in l for l in ls))
