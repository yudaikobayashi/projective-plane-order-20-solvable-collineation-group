"""gen.py -- input files for osearch.

  python gen.py n20        -> in_n20_full.txt (M prescribed by normalization), in_n20_C.txt (only C in M)
  python gen.py pg Q       -> in_pgQ.txt  : SL(2,5) inside SL(2,Q) acting on PG(2,Q) (Q = 5, 9, 11)
  python gen.py singer N   -> in_singerN.txt : Z_v (v = N^2+N+1) regular, one line orbit
"""
import sys, itertools

# ---------- finite fields (prime or 9) ----------
class GF:
    def __init__(self, q):
        self.q = q
        if q in (2, 3, 4, 5, 7, 11, 13):
            if q == 4:
                raise ValueError
            self.p = q; self.els = list(range(q))
            self.add = lambda a, b: (a + b) % q
            self.mul = lambda a, b: (a * b) % q
            self.neg = lambda a: (-a) % q
        elif q == 9:  # F3[i]/(i^2+1), element a+bi encoded 3*b+a
            self.p = 3; self.els = list(range(9))
            def add(x, y):
                return ((x % 3 + y % 3) % 3) + 3 * ((x // 3 + y // 3) % 3)
            def mul(x, y):
                a, b, c, d = x % 3, x // 3, y % 3, y // 3
                return ((a * c - b * d) % 3) + 3 * ((a * d + b * c) % 3)
            self.add = add; self.mul = mul
            self.neg = lambda x: ((-(x % 3)) % 3) + 3 * ((-(x // 3)) % 3)
        else:
            raise ValueError(q)
        self.one = 1; self.zero = 0
        self.inv = {a: b for a in self.els for b in self.els if self.mul(a, b) == 1}

def mat_mul(F, A, B):
    n = len(A)
    return tuple(tuple(
        _sum(F, [F.mul(A[i][k], B[k][j]) for k in range(n)]) for j in range(n)) for i in range(n))

def _sum(F, xs):
    s = 0
    for x in xs:
        s = F.add(s, x)
    return s

def sl2(F):
    out = []
    for a, b, c, d in itertools.product(F.els, repeat=4):
        if F.add(F.mul(a, d), F.neg(F.mul(b, c))) == 1:
            out.append(((a, b), (c, d)))
    return out

# ---------- SL(2,5) as abstract group ----------
F5 = GF(5)
X = sl2(F5)
Xi = {g: i for i, g in enumerate(X)}
NG = len(X)
assert NG == 120
MUL = [[Xi[mat_mul(F5, g, h)] for h in X] for g in X]
E = Xi[((1, 0), (0, 1))]
INV = [next(h for h in range(NG) if MUL[g][h] == E) for g in range(NG)]

def gen_sub(gens):
    S = {E}
    frontier = [E]
    while frontier:
        nf = []
        for a in frontier:
            for g in gens:
                b = MUL[a][g]
                if b not in S:
                    S.add(b); nf.append(b)
        frontier = nf
    return sorted(S)

def order(g):
    k, a = 1, g
    while a != E:
        a = MUL[a][g]; k += 1
    return k

Z = Xi[((4, 0), (0, 4))]
RHO = Xi[((0, 4), (1, 4))]          # trace -1 -> order 3
assert order(RHO) == 3 and order(Z) == 2

def normalizer(H):
    Hs = set(H)
    return [g for g in range(NG) if all(MUL[MUL[g][h]][INV[g]] in Hs for h in H)]

def coset_space(H):
    """left cosets gH, returns (list of frozensets, index map elem->coset id)"""
    Hs = sorted(H)
    cos = {}
    lst = []
    for g in range(NG):
        c = frozenset(MUL[g][h] for h in Hs)
        if c not in cos:
            cos[c] = len(lst); lst.append(c)
    elem2c = {}
    for c, i in cos.items():
        for g in c:
            elem2c[g] = i
    return lst, elem2c

def write_input(fn, n, G, mul, act, pivot, lines):
    P = len(act[0])
    with open(fn, 'w') as f:
        f.write(f"{n} {G} {P} {len(lines)} {pivot}\n")
        for r in mul:
            f.write(' '.join(map(str, r)) + '\n')
        for r in act:
            f.write(' '.join(map(str, r)) + '\n')
        for K, pre, cl in lines:
            f.write(f"{len(K)} " + ' '.join(map(str, K)) + '\n')
            f.write(f"{len(pre)} " + ' '.join(map(str, pre)) + '\n')
            f.write(f"{cl}\n")
    print('wrote', fn, 'P =', P, 'lines', len(lines))

def n20():
    Z6 = gen_sub([RHO, Z]); assert len(Z6) == 6
    Z3 = gen_sub([RHO]); assert len(Z3) == 3
    N3 = normalizer(Z3); assert len(N3) == 12
    s = next(g for g in N3 if order(g) == 4)
    # points: C, L20 = X/Z6, Om = X/Z3, R1, R2, R3 = X
    L20, l2c = coset_space(Z6)
    Om, o2c = coset_space(Z3)
    off = {}
    pts = [('C',)]
    for i in range(len(L20)): pts.append(('L', i))
    for i in range(len(Om)): pts.append(('O', i))
    for r in range(3):
        for g in range(NG): pts.append(('R', r, g))
    pid = {p: i for i, p in enumerate(pts)}
    assert len(pts) == 421
    # representative element of each coset
    Lrep = [min(c) for c in L20]; Orep = [min(c) for c in Om]
    act = []
    for h in range(NG):
        row = []
        for p in pts:
            if p[0] == 'C': row.append(pid[p])
            elif p[0] == 'L': row.append(pid[('L', l2c[MUL[h][Lrep[p[1]]]])])
            elif p[0] == 'O': row.append(pid[('O', o2c[MUL[h][Orep[p[1]]]])])
            else: row.append(pid[('R', p[1], MUL[h][p[2]])])
        act.append(row)
    C = pid[('C',)]
    ell_pre = [C] + [pid[('L', i)] for i in range(20)]
    # M: K = Z6, contains C, Omega pair {Z3, zZ3}, and Z6*1 in each R_r (normalization, NOTES sec 1)
    om1 = pid[('O', o2c[E])]
    M_full = [C, om1] + [pid[('R', r, E)] for r in range(3)]
    Xall = list(range(NG))
    lines_full = [(Xall, ell_pre, 0), (Z6, M_full, 1), (Z3, [], 2), ([E], [], 3), ([E], [], 3), ([E], [], 3)]
    write_input('in_n20_full.txt', 20, NG, MUL, act, C, lines_full)
    lines_C = [(Xall, ell_pre, 0), (Z6, [C], 1), (Z3, [], 2), ([E], [], 3), ([E], [], 3), ([E], [], 3)]
    write_input('in_n20_C.txt', 20, NG, MUL, act, C, lines_C)
    with open('n20_points.txt', 'w') as f:
        for i, p in enumerate(pts):
            f.write(f"{i} {p}\n")
        f.write(f"E={E} Z={Z} RHO={RHO} s={s}\n")

def embed_sl25(Fq):
    """homomorphism SL(2,5) -> SL(2,q) (injective), via generators a=[[1,1],[0,1]], b=[[0,-1],[1,0]]"""
    a = Xi[((1, 1), (0, 1))]; b = Xi[((0, 4), (1, 0))]
    assert len(gen_sub([a, b])) == 120
    Y = sl2(Fq)
    I = ((1, 0), (0, 1))
    def ordq(A):
        k, B = 1, A
        while B != I:
            B = mat_mul(Fq, B, A); k += 1
        return k
    As = [A for A in Y if ordq(A) == 5]
    Bs = [B for B in Y if ordq(B) == 4]
    for A in As:
        for Bm in Bs:
            img = {E: I}
            frontier = [E]
            ok = True
            while frontier and ok:
                nf = []
                for x in frontier:
                    for gx, gy in ((a, A), (b, Bm)):
                        y = MUL[x][gx]
                        v = mat_mul(Fq, img[x], gy)
                        if y in img:
                            if img[y] != v: ok = False; break
                        else:
                            img[y] = v; nf.append(y)
                    if not ok: break
                frontier = nf
            if ok and len(img) == 120 and len(set(img.values())) == 120:
                return img
    raise RuntimeError('no embedding')

def pg(q):
    Fq = GF(q)
    img = embed_sl25(Fq) if q != 5 else {g: X[g] for g in range(NG)}
    # points of PG(2,q): normalized vectors
    def norm(v):
        for c in v:
            if c != 0:
                ic = Fq.inv[c]
                return tuple(Fq.mul(ic, x) for x in v)
    pts = sorted({norm(v) for v in itertools.product(Fq.els, repeat=3) if any(v)})
    pid = {p: i for i, p in enumerate(pts)}
    P = len(pts); assert P == q * q + q + 1
    def g3(g):
        A = img[g]
        return ((A[0][0], A[0][1], 0), (A[1][0], A[1][1], 0), (0, 0, 1))
    act = []
    for g in range(NG):
        Mx = g3(g)
        row = []
        for p in pts:
            v = tuple(_sum(Fq, [Fq.mul(Mx[i][k], p[k]) for k in range(3)]) for i in range(3))
            row.append(pid[norm(v)])
        act.append(row)
    # lines as sets of points (line [a,b,c]: a x + b y + c z = 0)
    linesets = []
    for l in pts:
        S = frozenset(pid[p] for p in pts if _sum(Fq, [Fq.mul(l[i], p[i]) for i in range(3)]) == 0)
        linesets.append(S)
    lid = {S: i for i, S in enumerate(linesets)}
    # line orbits
    seen = set(); orbs = []
    for i, S in enumerate(linesets):
        if i in seen: continue
        orb = set()
        for g in range(NG):
            orb.add(lid[frozenset(act[g][x] for x in S)])
        seen |= orb
        K = [g for g in range(NG) if frozenset(act[g][x] for x in S) == S]
        orbs.append((S, K, len(orb)))
    pivot = pid[norm((0, 0, 1))]
    linf = pid[norm((0, 0, 1))]  # line z=0 has coordinates (0,0,1)
    lines = []
    cl = 0
    for S, K, ln in orbs:
        if len(K) == NG and pivot not in S:
            pre = sorted(S)               # the fixed line: prescribed completely
        elif pivot in S:
            pre = [pivot]
        else:
            pre = []
        lines.append((K, pre, cl)); cl += 1
        print('line orbit: len', ln, '|K|', len(K), 'pivot in', pivot in S)
    # point orbits summary
    seen = set()
    for p in range(P):
        if p in seen: continue
        orb = {act[g][p] for g in range(NG)}; seen |= orb
        print('point orbit len', len(orb))
    write_input(f'in_pg{q}.txt', q, NG, MUL, act, pivot, lines)

def singer(N):
    v = N * N + N + 1
    mul = [[(a + b) % v for b in range(v)] for a in range(v)]
    act = [[(g + p) % v for p in range(v)] for g in range(v)]
    write_input(f'in_singer{N}.txt', N, v, mul, act, 0, [([0], [], 0)])

if __name__ == '__main__':
    if sys.argv[1] == 'n20': n20()
    elif sys.argv[1] == 'pg': pg(int(sys.argv[2]))
    elif sys.argv[1] == 'singer': singer(int(sys.argv[2]))

# ---------- all 7 type pairs for n = 20 (no hand eliminations used) ----------
def subgroups_n20():
    Z3 = gen_sub([RHO]); Z6 = gen_sub([RHO, Z]); Dic3 = normalizer(Z3)
    TAU = Xi[((1, 1), (0, 1))]; assert order(TAU) == 5
    Z10 = gen_sub([TAU, Z]); Dic5 = normalizer(gen_sub([TAU]))
    o4 = [g for g in range(NG) if order(g) == 4]
    Q8 = None
    for a in o4:
        for b in o4:
            H = gen_sub([a, b])
            if len(H) == 8: Q8 = H; break
        if Q8: break
    SL23 = normalizer(Q8)
    Xall = list(range(NG))
    assert (len(Z6), len(Dic3), len(Z10), len(Dic5), len(Q8), len(SL23)) == (6, 12, 10, 20, 8, 24)
    return dict(Z3=Z3, Z6=Z6, Dic3=Dic3, Z10=Z10, Dic5=Dic5, Q8=Q8, SL23=SL23, X=Xall)

TYPES = {'20': ['Z6'], '5,15': ['SL23', 'Q8'], '10,10': ['Dic3', 'Dic3'],
         '1,1,6,12': ['X', 'X', 'Dic5', 'Z10'], '1,1,6,6,6': ['X', 'X', 'Dic5', 'Dic5', 'Dic5']}

def n20_type(pt, lt, tag):
    S = subgroups_n20()
    pts = [('C',)]
    spaces = []
    for t, hname in enumerate(TYPES[pt]):
        lst, e2c = coset_space(S[hname]); spaces.append((lst, e2c))
        for i in range(len(lst)): pts.append(('L', t, i))
    Om, o2c = coset_space(S['Z3'])
    for i in range(len(Om)): pts.append(('O', i))
    for r in range(3):
        for g in range(NG): pts.append(('R', r, g))
    assert len(pts) == 421, len(pts)
    pid = {p: i for i, p in enumerate(pts)}
    act = []
    for h in range(NG):
        row = []
        for p in pts:
            if p[0] == 'C': row.append(pid[p])
            elif p[0] == 'L':
                lst, e2c = spaces[p[1]]
                row.append(pid[('L', p[1], e2c[MUL[h][min(lst[p[2]])]])])
            elif p[0] == 'O': row.append(pid[('O', o2c[MUL[h][min(Om[p[1]])]])])
            else: row.append(pid[('R', p[1], MUL[h][p[2]])])
        act.append(row)
    C = pid[('C',)]
    ell = [i for i, p in enumerate(pts) if p[0] in ('C', 'L')]
    lines = [(S['X'], ell, 0)]
    for t, hname in enumerate(TYPES[lt]):
        lines.append((S[hname], [C], 10 + t))
    lines.append((S['Z3'], [], 2))
    for r in range(3): lines.append(([E], [], 3))
    write_input(f'in_type_{tag}.txt', 20, NG, MUL, act, C, lines)

def all_types():
    pairs = [('20', '20'), ('5,15', '5,15'), ('5,15', '10,10'), ('10,10', '5,15'), ('10,10', '10,10'),
             ('1,1,6,12', '1,1,6,12'), ('1,1,6,6,6', '1,1,6,6,6')]
    for k, (a, b) in enumerate(pairs):
        n20_type(a, b, f'{k}')
        print('type', k, a, '|', b)

if __name__ == '__main__' and sys.argv[1] == 'types':
    all_types()
