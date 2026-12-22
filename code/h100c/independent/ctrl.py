# Controls: in PG(2,q), q = 4, 8, 16, a group H fixing the flag (c,l), semiregular off l and on the
# lines not through c, with W = H_{m0} and exactly two W-orbits on m0 \ {c}.
# Builds the two-row array from the plane, checks the model equations, writes a case file for half2,
# and (mode "check") tests that the array of the plane is among the solutions found by half2.
import os, sys, itertools, ctypes
if os.name == 'nt':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
HERE = os.path.dirname(os.path.abspath(__file__))
POLY = {4: 0b111, 8: 0b1011, 16: 0b10011}

def gf(q):
    poly = POLY[q]; k = q.bit_length() - 1
    def mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1; a <<= 1
            if a >> k & 1: a ^= poly
        return r
    invt = {a: next(b for b in range(1, q) if mul(a, b) == 1) for a in range(1, q)}
    return mul, invt

def setup(q):
    mul, invt = gf(q)
    def norm(v):
        for x in v:
            if x:
                i = invt[x]; return tuple(mul(i, y) for y in v)
    pts = sorted({norm(v) for v in itertools.product(range(q), repeat=3) if any(v)})
    def mm(A, B):
        return tuple(tuple(_dot(A[i], [B[r][j] for r in range(3)]) for j in range(3)) for i in range(3))
    def _dot(u, v):
        s = 0
        for a, b in zip(u, v): s ^= mul(a, b)
        return s
    def mv(A, v):
        return tuple(_dot(A[i], v) for i in range(3))
    def matnorm(A):
        flat = [x for r in A for x in r]
        for x in flat:
            if x:
                i = invt[x]; return tuple(tuple(mul(i, y) for y in r) for r in A)
    I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    J = ((1, 1, 0), (0, 1, 1), (0, 0, 1))
    def M(t): return ((1, 0, t), (0, 1, 0), (0, 0, 1))
    if q == 4: gens = [J]
    elif q == 8: gens = [J, M(2)]
    else: gens = [J, M(2), M(4)]
    elems = [I]; S = {I}; fr = [I]
    while fr:
        nf = []
        for A in fr:
            for g in gens:
                B = matnorm(mm(A, g))
                if B not in S: S.add(B); elems.append(B); nf.append(B)
        fr = nf
    N = len(elems); idx = {A: i for i, A in enumerate(elems)}
    tab = [[idx[matnorm(mm(A, B))] for B in elems] for A in elems]
    pidx = {p: i for i, p in enumerate(pts)}
    act = [[pidx[norm(mv(A, p))] for p in pts] for A in elems]
    # lines as sets of points
    lines = sorted({frozenset(i for i, p in enumerate(pts) if _dot(L, p) == 0) for L in pts}, key=sorted)
    lidx = {L: i for i, L in enumerate(lines)}
    lact = [[lidx[frozenset(act[h][x] for x in L)] for L in lines] for h in range(N)]
    c = pidx[(1, 0, 0)]
    l = lidx[frozenset(i for i, p in enumerate(pts) if p[2] == 0)]
    return dict(N=N, tab=tab, act=act, lines=lines, lact=lact, c=c, l=l, npts=len(pts), q=q)

def build(q):
    d = setup(q); N, tab, act, lines, lact, c, l = d['N'], d['tab'], d['act'], d['lines'], d['lact'], d['c'], d['l']
    L_l = lines[l]
    assert all(act[h][c] == c for h in range(N)) and all(lact[h][l] == l for h in range(N))
    for x in range(d['npts']):
        if x not in L_l:
            assert len({act[h][x] for h in range(N)}) == N, "not semiregular on points"
    for L in range(len(lines)):
        if c not in lines[L]:
            assert len({lact[h][L] for h in range(N)}) == N, "not semiregular on lines"
    m0 = next(L for L in range(len(lines)) if c in lines[L] and L != l)
    W = [h for h in range(N) if lact[h][m0] == m0]
    pts_m0 = sorted(x for x in lines[m0] if x != c)
    reps = []; cov = set()
    for x in pts_m0:
        if x not in cov:
            reps.append(x); cov |= {act[w][x] for w in W}
    assert len(reps) == 2, reps
    Lreps = []; covL = set()
    for L in range(len(lines)):
        if c not in lines[L] and L not in covL:
            Lreps.append(L); covL |= {lact[h][L] for h in range(N)}
    D = [[sorted(h for h in range(N) if act[h][x] in lines[L]) for L in Lreps] for x in reps]
    inv = [next(y for y in range(N) if tab[x][y] == 0) for x in range(N)]
    Ws = set(W); n = q
    for i in range(2):
        for i2 in range(2):
            coef = [0] * N
            for j in range(len(Lreps)):
                for a in D[i][j]:
                    for b in D[i2][j]:
                        coef[tab[inv[a]][b]] += 1
            want = [(n if (x == 0 and i == i2) else 0) if x in Ws else 1 for x in range(N)]
            assert coef == want, (i, i2, coef)
    print(f"PG(2,{q}): |H|={N}, |W|={len(W)}, columns={len(Lreps)}, row sizes {[len(b) for b in D[0]]} / {[len(b) for b in D[1]]}; model equations hold")
    os.makedirs(os.path.join(HERE, 'ctrl'), exist_ok=True)
    with open(os.path.join(HERE, 'ctrl', f'pg{q}.txt'), 'w') as fo:
        fo.write(f"{N} {n}\n")
        for i in range(N): fo.write(" ".join(map(str, tab[i])) + "\n")
        fo.write(" ".join(map(str, sorted(W))) + "\n")
    with open(os.path.join(HERE, 'ctrl', f'pg{q}.true'), 'w') as fo:
        fo.write(repr(D) + "\n")
    return D, tab, inv, W

def check(q):
    D, tab, inv, W = build(q)
    N = len(tab)
    Ws = set(W)
    coset = {}
    k = 0
    for x in range(N):
        if x not in coset:
            for w in W: coset[tab[x][w]] = k
            k += 1
    sols = set()
    fn = os.path.join(HERE, 'ctrl', f'pg{q}.sols')
    for line in open(fn):
        a, b = line.split('|')
        sols.add((tuple(tuple(x) for x in eval(a)), tuple(tuple(sorted(x)) for x in eval(b))))
    c = len(D[0])
    def canon_translates(B):
        best = None; gs = []
        for x in B:
            g = inv[x]
            T = sorted(tab[g][y] for y in B)
            if best is None or T < best: best, gs = T, [g]
            elif T == best: gs.append(g)
        return gs
    found = False
    sizes = [len(b) for b in D[0]]
    for perm in itertools.permutations(range(c)):
        if any(sizes[perm[i]] < sizes[perm[i + 1]] for i in range(c - 1)): continue
        choices = []
        for j in perm:
            if D[0][j]:
                gs = canon_translates(D[0][j])
            else:
                gs = [inv[x] for x in D[1][j]]
            opts = []
            for g in gs:
                r1 = tuple(sorted(tab[g][y] for y in D[0][j])); r2 = tuple(sorted(tab[g][y] for y in D[1][j]))
                opts.append((r1, r2))
            choices.append(opts)
        for pick in itertools.product(*choices):
            key = (tuple(p[0] for p in pick), tuple(p[1] for p in pick))
            if key in sols:
                found = True; break
        if found: break
    print(f"PG(2,{q}): solutions found by half2 = {len(sols)} distinct; array of the plane among them: {found}")

if __name__ == '__main__':
    mode = sys.argv[1]; q = int(sys.argv[2])
    if mode == 'build': build(q)
    else: check(q)
