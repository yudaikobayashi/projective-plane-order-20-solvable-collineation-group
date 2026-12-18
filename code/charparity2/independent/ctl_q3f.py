# Independent control for Lemma Q3 (a different sample from the author's ctl_q3.py), and an extra check of the isometry over Q (Hasse-Minkowski).
# Sample: subgroups G of the monomial group of PG(2,p). Homomorphism rho: monomial A (A[i][s(i)] = d_i) -> signed permutation R (R[i][s(i)] = (d_i/p)),
#   replaced by -R if det R = -1. Scalars go to the identity, so rho is defined on PGL; the image lies in the rotation group of the cube (= S4).
#   (i) image irreducible on Z^3 (A4, S4): 3-dimensional orthogonal character (W = Z^3, beta = identity).
#   (ii) image keeps the axis e_k (up to sign) and is absolutely irreducible on the other 2 coordinates (D8 etc.): 2-dimensional character (W = Z^2, beta = identity).
# Lemma Q3 (n = p): r = sum m_O is even, and prod (|O|/d)^{m_O} delta_O * (-1)^{r/2} is a square mod p. Points and lines.
# Extra: for the real linear characters (trivial, and the sign of the permutation of the 3 coordinate points), check h_L = p h_P (with the J correction for the trivial one)
#   at all places (Hasse invariants). This also tests the code used below for n = 20.
import ctypes, itertools, random, sys
from fractions import Fraction
from math import gcd
try: ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass
random.seed(20261218)

# ---------- rational quadratic forms ----------
def factor(n):
    n = abs(n); f = {}; d = 2
    while d * d <= n:
        while n % d == 0: f[d] = f.get(d, 0) + 1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0) + 1
    return f
def sqfree(x):   # rational -> representative of its square class (square-free integer)
    x = Fraction(x); a = x.numerator * x.denominator
    s = -1 if a < 0 else 1; r = 1
    for q, e in factor(a).items():
        if e % 2: r *= q
    return s * r
def leg(a, q): a %= q; return 0 if a == 0 else (1 if pow(a, (q - 1) // 2, q) == 1 else -1)
def hilbert(a, b, q):
    a, b = sqfree(a), sqfree(b)
    def split(x):
        v = 0
        while x % q == 0: x //= q; v += 1
        return v, x
    va, ua = split(a); vb, ub = split(b)
    if q == 2:
        eps = lambda u: ((u - 1) // 2) % 2
        om = lambda u: ((u * u - 1) // 8) % 2
        e = eps(ua) * eps(ub) + va * om(ub) + vb * om(ua)
        return -1 if e % 2 else 1
    s = (-1) ** ((va * vb * ((q - 1) // 2)) % 2)
    return s * (leg(ua, q) ** vb) * (leg(ub, q) ** va)
def hasse(diag, q):
    h = 1
    for i in range(len(diag)):
        for j in range(i + 1, len(diag)): h *= hilbert(diag[i], diag[j], q)
    return h
def isometric(F1, F2):
    # isometry of diagonal forms over Q: dimension, signature, discriminant (square class in Q), Hasse invariants at all primes
    if len(F1) != len(F2): return False, 'dim'
    if sum(1 for x in F1 if x < 0) != sum(1 for x in F2 if x < 0): return False, 'sig'
    d1 = 1; d2 = 1
    for x in F1: d1 = sqfree(d1 * sqfree(x))
    for x in F2: d2 = sqfree(d2 * sqfree(x))
    if d1 != d2: return False, 'disc'
    F1 = [sqfree(x) for x in F1]; F2 = [sqfree(x) for x in F2]
    ps = {2}
    for x in F1 + F2: ps |= set(factor(x))
    for q in sorted(ps):
        if hasse(F1, q) != hasse(F2, q): return False, f'Hasse@{q}'
    return True, ''
def witt_zero(F):   # is F hyperbolic (Witt class 0)?
    m = len(F)
    if m % 2: return False, 'odd'
    return isometric(F, [1, -1] * (m // 2))

# self-test of the Hilbert symbol: product formula prod_v (a,b)_v = 1 (at infinity -1 iff a,b < 0)
for a, b in itertools.product([-15, -6, -3, -2, -1, 2, 3, 5, 6, 7, 10, 14, 15, 21, 35, 30, -35, 22, 33], repeat=2):
    ps = {2} | set(factor(a)) | set(factor(b))
    pr = (-1 if a < 0 and b < 0 else 1)
    for q in ps: pr *= hilbert(a, b, q)
    assert pr == 1, (a, b)

# ---------- lattices ----------
def det(M):
    M = [[Fraction(x) for x in r] for r in M]; n = len(M); d = Fraction(1)
    for i in range(n):
        piv = next((k for k in range(i, n) if M[k][i] != 0), None)
        if piv is None: return Fraction(0)
        if piv != i: M[i], M[piv] = M[piv], M[i]; d = -d
        d *= M[i][i]
        for k in range(i + 1, n):
            f = M[k][i] / M[i][i]
            for j in range(i, n): M[k][j] -= f * M[i][j]
    return d
def nullspace(rows, k):
    # basis (integer vectors) of the kernel of the rational matrix rows (k entries per row)
    A = [[Fraction(x) for x in r] for r in rows]; piv = []; r = 0
    for c in range(k):
        p_ = next((i for i in range(r, len(A)) if A[i][c] != 0), None)
        if p_ is None: continue
        A[r], A[p_] = A[p_], A[r]; pv = A[r][c]; A[r] = [x / pv for x in A[r]]
        for i in range(len(A)):
            if i != r and A[i][c] != 0:
                f = A[i][c]; A[i] = [x - f * y for x, y in zip(A[i], A[r])]
        piv.append(c); r += 1
    free = [c for c in range(k) if c not in piv]; B = []
    for f in free:
        v = [Fraction(0)] * k; v[f] = Fraction(1)
        for i, c in enumerate(piv): v[c] = -A[i][f]
        L = 1
        for x in v: L = L * x.denominator // gcd(L, x.denominator)
        B.append([int(x * L) for x in v])
    return B
def sat_disc(B):
    # discriminant of the saturated lattice (Q-span meet Z^k) = det(B B^T) / (gcd of maximal minors)^2
    m = len(B)
    if m == 0: return 1
    k = len(B[0]); g = 0
    for cols in itertools.combinations(range(k), m):
        g = gcd(g, int(det([[B[i][c] for c in cols] for i in range(m)])))
    G = [[sum(x * y for x, y in zip(B[i], B[j])) for j in range(m)] for i in range(m)]
    return Fraction(det(G)) / (g * g)

# ---------- the sample in PG(2,p) ----------
def run(p, trials, st):
    pts = sorted({tuple(x * pow(next(a for a in v if a), p - 2, p) % p for x in v) for v in itertools.product(range(p), repeat=3) if any(v)})
    idx = {v: i for i, v in enumerate(pts)}; npt = len(pts)
    def norm(v):
        a = next(x for x in v if x); ia = pow(a, p - 2, p); return tuple(x * ia % p for x in v)
    def act(A, v): return tuple(sum(A[i][j] * v[j] for j in range(3)) % p for i in range(3))
    def adjT(A):
        c = lambda i, j: (A[(i+1)%3][(j+1)%3]*A[(i+2)%3][(j+2)%3] - A[(i+1)%3][(j+2)%3]*A[(i+2)%3][(j+1)%3]) % p
        return [[c(i, j) for j in range(3)] for i in range(3)]
    def elem(s, d):
        A = [[0]*3 for _ in range(3)]
        for i in range(3): A[i][s[i]] = d[i]
        R = [[0]*3 for _ in range(3)]
        for i in range(3): R[i][s[i]] = leg(d[i], p)
        if det(R) < 0: R = [[-x for x in r] for r in R]
        sg = 1 if sum(1 for i in range(3) for j in range(i) if s[j] > s[i]) % 2 == 0 else -1
        return (tuple(idx[norm(act(A, v))] for v in pts), tuple(idx[norm(act(adjT(A), v))] for v in pts),
                tuple(tuple(r) for r in R), sg)
    def mul(a, b):
        R = tuple(tuple(sum(a[2][i][t] * b[2][t][j] for t in range(3)) for j in range(3)) for i in range(3))
        return (tuple(a[0][i] for i in b[0]), tuple(a[1][i] for i in b[1]), R, a[3] * b[3])
    perms = list(itertools.permutations(range(3)))
    for t in range(trials):
        gens = [elem(random.choice(perms), [random.randrange(1, p) for _ in range(3)]) for _ in range(random.choice([2, 2, 3]))]
        e = (tuple(range(npt)), tuple(range(npt)), ((1,0,0),(0,1,0),(0,0,1)), 1)
        G = {e[0]: e}; fr = [e]
        while fr:
            x = fr.pop()
            for g in gens:
                y = mul(g, x)
                if y[0] not in G: G[y[0]] = y; fr.append(y)
                else: assert G[y[0]][2] == y[2] and G[y[0]][3] == y[3]   # rho and the sign are well defined on PGL
        G = list(G.values()); N = len(G)
        if N % p == 0: continue
        # choice of character
        tr3 = sum(sum(g[2][i][i] for i in range(3)) ** 2 for g in G)
        cases = []
        if tr3 == N: cases.append(('3dim', [0, 1, 2]))
        else:
            for k in range(3):
                if all(abs(g[2][k][k]) == 1 for g in G):
                    co = [c for c in range(3) if c != k]
                    if sum(sum(g[2][c][c] for c in co) ** 2 for g in G) == N: cases.append(('2dim', co))
        for side in (0, 1):
            seen = [False] * npt; orbs = []
            for y in range(npt):
                if seen[y]: continue
                O = {g[side][y] for g in G}
                for z in O: seen[z] = True
                orbs.append((len(O), [g for g in G if g[side][y] == y]))
            st['orbits'] = st.get('orbits', 0) + len(orbs)
            for kind, co in cases:
                d = len(co); r = 0; val = 1; nod = 1; nos = 1
                for L, H in orbs:
                    rows = []
                    for g in H:
                        for i in co: rows.append([g[2][i][j] - (1 if i == j else 0) for j in co])
                    B = nullspace(rows, d); m = len(B); dl = sat_disc(B)
                    r += m
                    if m:
                        f = Fraction(L, d) ** m * dl
                        val = val * (f.numerator % p) * pow(f.denominator % p, p - 2, p) % p
                        g0 = Fraction(L, d) ** m
                        nod = nod * (g0.numerator % p) * pow(g0.denominator % p, p - 2, p) % p
                key = (p, kind); st.setdefault(key, [0, 0, 0, 0, set()])
                s = st[key]; s[0] += 1; s[4].add(N)
                ok = r % 2 == 0 and leg(val * pow(-1, r // 2, p) % p, p) == 1
                if not ok: s[1] += 1; print('fails', p, kind, N, side, r, val)
                if r % 2 == 0 and leg(val, p) != 1: s[2] += 1                                   # condition without the sign
                if r % 2 == 0 and leg(nod * pow(-1, r // 2, p) % p, p) != 1: s[3] += 1          # condition without delta_O
            # real linear characters: isometry over Q at all places
        for chi in ('triv', 'sgn'):
            if chi == 'sgn' and all(g[3] == 1 for g in G): continue
            forms = []
            for side in (0, 1):
                seen = [False] * npt; D = []
                for y in range(npt):
                    if seen[y]: continue
                    O = {g[side][y] for g in G}
                    for z in O: seen[z] = True
                    if chi == 'triv' or all(g[3] == 1 for g in G if g[side][y] == y): D.append(len(O))
                forms.append(D)
            DP, DL = forms; v = npt
            if chi == 'triv': F = DL + [-v] + [-p * x for x in DP] + [p * v]
            else: F = DL + [-p * x for x in DP]
            ok, why = witt_zero(F)
            key = ('HM', p, chi); st[key] = st.get(key, [0, 0]); st[key][0] += 1
            if not ok: st[key][1] += 1; print('fails over Q', p, chi, N, why)

st = {}
for p, T in [(5, 150), (7, 150), (11, 100), (13, 60), (17, 30)]:
    run(p, T, st)
for k, s in sorted((k, s) for k, s in st.items() if isinstance(k, tuple) and k[0] != 'HM'):
    print(f'Q3 p = {k[0]} {k[1]}: {s[0]} checks (group orders {sorted(s[4])[:6]}...{max(s[4]) if s[4] else 0}), failures {s[1]}. Comparison: without the sign {s[2]}, without delta_O {s[3]} failures')
for k, s in sorted((k, s) for k, s in st.items() if isinstance(k, tuple) and k[0] == 'HM'):
    print(f'isometry over Q p = {k[1]} {k[2]}: {s[0]} groups, failures {s[1]}')
sys.stdout.flush()

# ---------- apply the isometry over Q (all places, not only 5) to the candidate shapes for n = 20 ----------
n = 20; v = 421
def check(name, DP, DL, triv=False):
    F = (DL + [-v] + [-n * x for x in DP] + [n * v]) if triv else (DL + [-n * x for x in DP])
    ok, why = witt_zero([Fraction(x) for x in F])
    print(f'  {name}: {"no contradiction" if ok else "contradiction (" + why + ")"}')
A2 = lambda c: [2 * c, 6 * c]                 # A2 lattice = <2, 6> over Q
print('candidates for n = 20 (same shape on points and lines, or pairs with equal fixed-point counts)')
# 2O
O2 = dict(triv=[1, 2, 12, 6, 16] + [48] * 8, sgn=[2, 12, 6, 16] + [48] * 8,
          s4=[Fraction(12, 3), Fraction(16, 3) * 3] + [16] * 24,
          s3=A2(Fraction(12, 2)) + A2(Fraction(6, 2)) + sum([A2(24) for _ in range(8)], []))
print('2O'); check('trivial', O2['triv'], O2['triv'], True); check('sign', O2['sgn'], O2['sgn'])
check('3-dim via S4', O2['s4'], O2['s4']); check('2-dim via S3', O2['s3'], O2['s3'])
# (Z4×Z4)⋊Z3
shapes = dict(A=(2, 2, 0, 0, 1), B=(1, 5, 1, 0, 0), C=(1, 1, 1, 2, 0), D=(0, 0, 2, 0, 1))
def zz(s):
    xA, xV, xZ, x2, x1 = s
    triv = [1] + [1] * xA + [3] * xV + [4] * xZ + [6] * x2 + [12] * x1 + [16] * 4 + [48] * 7
    a4 = [2] * x2 + [4] * xZ + [16] * 4 + [4] * (3 * x1) + [16] * 21
    return triv, a4
print('(Z4xZ4):Z3 (f_4: A 9, B 17, C 9, D 1)')
for a, b in [('A', 'A'), ('B', 'B'), ('C', 'C'), ('D', 'D'), ('A', 'C'), ('C', 'A')]:
    tP, aP = zz(shapes[a]); tL, aL = zz(shapes[b])
    check(f'points {a}, lines {b}, trivial', tP, tL, True); check(f'points {a}, lines {b}, 3-dim via A4', aP, aL)
# Z3⋊Z4
print('Z3⋊Z4')
for n3, n6 in [(4, 1), (0, 3)]:
    triv = [1, 4, 2] + [12] * 33 + [3] * n3 + [6] * n6
    o2 = [4, 2] + [12] * 33 + [6] * n6
    s3 = sum([A2(6) for _ in range(33)], []) + sum([A2(3) for _ in range(n6)], []) + [Fraction(3, 2) * 6] * n3
    check(f'(length 3, length 6) = ({n3},{n6}) trivial', triv, triv, True); check(f'({n3},{n6}) order 2', o2, o2); check(f'({n3},{n6}) 2-dim via S3', s3, s3)
# sensitivity: a fictitious shape (Q2's sum stays even, the separate parities of v_2 and v_3 change)
print('sensitivity check (fictitious shape)')
def parts(rem, mx):
    if rem == 0: yield []; return
    for d in [x for x in (24, 16, 12, 8, 6, 4, 3, 2, 1) if x <= min(rem, mx)]:
        for r in parts(rem - d, d): yield [d] + r
def vq(x, q):
    k = 0
    while x % q == 0: x //= q; k += 1
    return k
for pt in parts(36, 24):
    D = [1] + pt + [48] * 8
    a2 = sum(vq(x, 2) for x in D); a3 = sum(vq(x, 3) for x in D)
    if len(D) % 2 == 1 and (a2 + a3) % 2 == 0 and a2 % 2 == 1:
        print('  fictitious shape', D[:len(D) - 8], '+ 48x8: passes Lemma P and the trivial-character condition of Q2 (odd number of orbits, v2+v3 even), v2 odd')
        check('over Q', D, D, True); break
