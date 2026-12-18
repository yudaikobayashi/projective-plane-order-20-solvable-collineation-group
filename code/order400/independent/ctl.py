# Control (independent): does rdsrev.exe find solutions for the type (b) groups G_f = {(x,y) -> (x + f(d) y + b, y + d)} of PG(2,q) (f an additive bijection)?
# Each D found is checked directly against D^{-1}D = |D| + G - N. Also: the number of solutions of the search constrained by an image E modulo a central subgroup K
# must equal the number of unconstrained solutions with image E. f = 0 (q even) is not regular on lines, so 0 solutions are expected.
import subprocess, os, sys, itertools, collections
os.environ['ALLSOL'] = '1'
def gf(q):
    if q in (5, 7): return list(range(q)), (lambda a, b: (a + b) % q), (lambda a, b: a * b % q), q
    k = {4: 2, 8: 3, 16: 4}[q]; poly = {2: 7, 3: 11, 4: 19}[k]
    def m(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            a <<= 1; b >>= 1
            if a >> k: a ^= poly
        return r
    return list(range(q)), (lambda a, b: a ^ b), m, 2
def run(q, fname, f, Kgen=None):
    F, ad, mu, p = gf(q)
    el = [(b, d) for b in F for d in F]; ix = {x: i for i, x in enumerate(el)}
    m = lambda x, y: (ad(ad(x[0], y[0]), mu(f(x[1]), y[1])), ad(x[1], y[1]))
    T = [[ix[m(x, y)] for y in el] for x in el]
    N = [ix[(b, F[0])] for b in F]
    e = ix[(0, 0)]
    abel = all(T[a][b] == T[b][a] for a in range(len(el)) for b in range(len(el)))
    def solve(qmap, k, E, r0, limit=0):
        s = f'{len(el)}\n' + '\n'.join(' '.join(map(str, r)) for r in T) + f'\n{len(N)} ' + ' '.join(map(str, N)) + f'\n{k}\n' + ' '.join(map(str, qmap)) + '\n' + ' '.join(map(str, E)) + f'\n{r0}\n'
        open('ctl_in.txt', 'w').write(s)
        o = subprocess.run(['./rdsrev.exe', 'ctl_in.txt', str(limit)], capture_output=True, text=True).stdout.strip().split('\n')
        sols = [list(map(int, l.split()[1:])) for l in o if l.startswith('sol:')]
        return o[-1], sols
    last, sols = solve([0] * len(el), 1, [q], e)
    inv = [next(j for j in range(len(el)) if T[i][j] == e) for i in range(len(el))]
    for D in sols:   # direct check
        c = collections.Counter(T[inv[a]][b] for a in D for b in D if a != b)
        assert all(c[x] == (0 if x in N else 1) for x in range(len(el))), 'bad'
    msg = f'q={q} {fname} {"abelian" if abel else "nonabelian"}: unconstrained {last}'
    if Kgen is not None and sols:
        # K = {(b,0): b in <Kgen>} (central). Numbering of the quotient
        K = {(0, 0)}; ch = True
        while ch:
            new = {(ad(x[0], Kgen), 0) for x in K} | K; ch = len(new) > len(K); K = new
        Kc = {}; qmap = [0] * len(el)
        for i, x in enumerate(el):
            key = min(ix[m(x, kk)] for kk in K)
            qmap[i] = Kc.setdefault(key, len(Kc))
        k = len(Kc)
        imgs = collections.Counter(tuple(collections.Counter(qmap[x] for x in D)[j] for j in range(k)) for D in sols)
        okc = 0
        for Ei, c in imgs.items():
            r, ss = solve(qmap, k, list(Ei), e)
            assert len(ss) == c, (Ei, c, len(ss)); okc += 1
        msg += f' / quotient |K|={len(K)}: {len(imgs)} images, constrained counts all agree'
    print(msg); sys.stdout.flush()
for q in (4, 5, 7, 8):
    F, ad, mu, p = gf(q)
    run(q, 'f=id', lambda d: d, Kgen=1)
    if p == 2:
        run(q, 'f=d^2', lambda d, mu=mu: mu(d, d), Kgen=1)
        run(q, 'f=0', lambda d: 0)
    else:
        run(q, 'f=2d', lambda d, mu=mu: mu(2, d), Kgen=None)
