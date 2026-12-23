# ctrl.py -- positive controls for elq.py: PG(2, q), q = 8 (u = 2) and q = 16 (u = 4).
# H = subgroup of the unitriangular group M(a,b,d) = [[1,a,b],[0,1,d],[0,0,1]] over F_q,
#   M(a,b,d)M(a',b',d') = M(a+a', b+b'+a d', d+d').
# c = (1,0,0), l : w = 0.  E(c,l) = {M(0,b,0)}.  H = <g_1..g_k> Z0, g_i = M(a_i,0,d_i), Z0 < E(c,l) of order 2u,
# U < Z0 of order u, z in Z0 - U.  Same shape as n = 20: H semiregular off l and on the lines not through c,
# H/Z0 free on the lines != l through c and on l - {c}, r = n/(2u) = 2 classes orbits per line through c.
import itertools, sys, random
import numpy as np
from elq import *

def gf(m, poly):
    q = 1 << m
    def mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            a <<= 1
            if a & q: a ^= poly
            b >>= 1
        return r
    return q, mul

def build(m, poly, gens, Z0, U, zel, seed=0, verbose=True):
    q, fm = gf(m, poly)
    n = q; u = len(U)
    def hm(x, y): return (x[0] ^ y[0], x[1] ^ y[1] ^ fm(x[0], y[2]), x[2] ^ y[2])
    H = {(0, 0, 0)}
    frontier = [(0, 0, 0)]
    G0 = [(a, 0, d) for a, d in gens] + [(0, b, 0) for b in Z0]
    while frontier:
        new = []
        for h in frontier:
            for g in G0:
                x = hm(h, g)
                if x not in H: H.add(x); new.append(x)
        frontier = new
    H = sorted(H)
    assert all((0, b, 0) in H for b in Z0)
    assert sorted(b for (a, b, d) in H if a == 0 and d == 0) == sorted(Z0), "H meets E(c,l) in more than Z0"
    assert all((a != 0 and d != 0) or (a == 0 and d == 0) for (a, b, d) in H)
    Uset = {(0, b, 0) for b in U}
    # Hbar = H/U
    cos = {}
    reps = []
    for h in H:
        c = frozenset(hm(h, x) for x in Uset)
        if c not in cos: cos[c] = len(reps); reps.append(h)
    cl = {h: cos[c] for c in cos for h in c}
    N = len(reps)
    mul = [[cl[hm(reps[i], reps[j])] for j in range(N)] for i in range(N)]
    assert all(mul[i][j] == mul[j][i] for i in range(N) for j in range(N)), "Hbar not abelian"
    G = Grp(mul, cl[(0, zel, 0)])
    # action on affine points (x,y) and on lines x = beta*y + gamma  (beta,gamma)
    def actp(h, p): return (p[0] ^ fm(h[0], p[1]) ^ h[1], p[1] ^ h[2])
    def actl(h, L):
        be, ga = L
        return (be ^ h[0], fm(be ^ h[0], h[2]) ^ ga ^ h[1])
    def inc(p, L): return p[0] == (fm(L[0], p[1]) ^ L[1])
    # sanity: action is a homomorphism and preserves incidence (sample)
    rnd = random.Random(seed)
    for _ in range(200):
        h1, h2 = rnd.choice(H), rnd.choice(H); p = (rnd.randrange(q), rnd.randrange(q)); L = (rnd.randrange(q), rnd.randrange(q))
        assert actp(hm(h1, h2), p) == actp(h1, actp(h2, p))
        assert actl(hm(h1, h2), L) == actl(h1, actl(h2, L))
        assert inc(p, L) == inc(actp(h1, p), actl(h1, L))
    pcl = lambda p: frozenset(actp(x, p) for x in Uset)
    lcl = lambda L: frozenset(actl(x, L) for x in Uset)
    # rows: orbits of H on c-lines (y values), base line y0; on it the classes, Wbar-orbits
    Wb = [(0, 0, 0), (0, zel, 0)]
    rows = []; seen_y = set()
    for y0 in range(q):
        if y0 in seen_y: continue
        seen_y |= {actp(h, (0, y0))[1] for h in H}
        seenc = set()
        for x0 in range(q):
            c = pcl((x0, y0))
            if c in seenc: continue
            seenc |= {pcl(actp(w, (x0, y0))) for w in Wb}
            rows.append(((x0, y0), len(seen_y)))      # (base point, c-line orbit label)
    cols = []; seen_b = set()
    for b0 in range(q):
        if b0 in seen_b: continue
        seen_b |= {actl(h, (b0, 0))[0] for h in H}
        seenc = set()
        for g0 in range(q):
            c = lcl((b0, g0))
            if c in seenc: continue
            seenc |= {lcl(actl(w, (b0, g0))) for w in Wb}
            cols.append((b0, g0))
    # shuffle the base points/lines inside their orbits so that the control is not in a special position
    rows2 = []
    for (p, a) in rows:
        w = rnd.choice(Wb + [(0, b, 0) for b in Z0])     # stay on the same c-line: element of Z0
        rows2.append((actp(w, p), a))
    rows = rows2
    cols = [actl(rnd.choice([(0, b, 0) for b in Z0]), L) for L in cols]
    R, C = len(rows), len(cols)
    def clinc(P, Lc): return any(inc(p, L) for p in P for L in Lc)
    T = [[set() for _ in range(C)] for _ in range(R)]
    for i, (p, a) in enumerate(rows):
        for s in range(N):
            P = pcl(actp(reps[s], p))
            for j, L in enumerate(cols):
                if clinc(P, lcl(L)): T[i][j].add(s)
    same = lambda i, k: rows[i][1] == rows[k][1]
    if verbose:
        print("q", q, "|H|", len(H), "u", u, "|Hbar|", N, "rows", R, "cols", C,
              "Hbar exponent", max(next(k for k in range(1, 99) if pw(G, g, k) == G.e) for g in range(N)))
        print(" cell sizes row 0:", [len(c) for c in T[0]])
    return G, T, same, n, u

def pw(G, g, k):
    r = G.e
    for _ in range(k): r = G.mul[r][g]
    return r

def control(name, m, poly, gens, Z0, U, zel):
    print("==", name)
    G, T, same, n, u = build(m, poly, gens, Z0, U, zel)
    R, C = len(T), len(T[0])
    okfull = check_full(G, T, same, n, u)
    print(" model equations in Z[Hbar] hold for the real array:", okfull)
    # partial transversals
    pt = all(len({G.rep[s] for s in T[i][j]}) == len(T[i][j]) for i in range(R) for j in range(C))
    print(" cells are partial transversals of Wbar:", pt)
    supp = [[{G.rep[s] for s in T[i][j]} for j in range(C)] for i in range(R)]
    print(" supports satisfy the even part:", check_even(G, supp, same, n, u))
    S = Stage2(G, supp, same, n, u)
    ns = S.run(maxsols=10 ** 6)
    # is the real array (after the gauge) among the solutions?
    found = False
    # gauge the real array: z-translate rows/columns so that the fixed positions are +
    real = {i: np.array([1 if p in T[i][j] else -1 for (j, p) in S.E[i]], dtype=np.int8) for i in range(R)}
    # solve the gauge by propagation in the search order
    rs = [None] * R; cs = [None] * C
    edges = [(i, S.E[i][a][0], int(real[i][a])) for i in range(R) for a in S.fixed[i]]
    changed = True
    while True:
        changed = False
        for (i, j, v) in edges:
            if rs[i] is not None and cs[j] is None: cs[j] = v * rs[i]; changed = True
            elif rs[i] is None and cs[j] is not None: rs[i] = v * cs[j]; changed = True
        if not changed:
            un = [i for (i, j, v) in edges if rs[i] is None]
            if not un: break
            rs[un[0]] = 1
    assert all(rs[i] * cs[j] * v == 1 for (i, j, v) in edges)
    rs = [1 if x is None else x for x in rs]; cs = [1 if x is None else x for x in cs]
    g = {i: np.array([real[i][a] * rs[i] * cs[S.E[i][a][0]] for a in range(S.L[i])], dtype=np.int8) for i in range(R)}
    for sol in S.sols:
        if sol is not None and all((sol[i] == g[i]).all() for i in range(R)): found = True
    print(" stage 2 on the real supports: solutions", ns, "nodes", S.nodes, "real array found:", found)
    allok = all(check_full(G, S.lift(sol), same, n, u) for sol in S.sols[:200] if sol is not None)
    print(" all listed solutions pass the full check:", allok)
    return okfull and pt and found and allok

if __name__ == "__main__":
    res = []
    # PG(2,8): F8 = F2[t]/(t^3+t+1). g = M(a,0,d), g^2 = M(0,ad,0).
    # (i) Hbar = Z4: U = {0,1}, ad = 2 not in U, Z0 = {0,1,2,3}
    res.append(control("PG(2,8), Hbar = Z4", 3, 0b1011, [(1, 2)], [0, 1, 2, 3], [0, 1], 2))
    # (ii) Hbar = Z2^2: U = {0, ad}
    res.append(control("PG(2,8), Hbar = Z2 x Z2", 3, 0b1011, [(1, 2)], [0, 1, 2, 3], [0, 2], 1))
    # PG(2,16): F16 = F2[t]/(t^4+t+1). d_i = lam*a_i so that H is abelian; squares lam*a^2.
    q, fm = gf(4, 0b10011)
    for lam, a1, a2 in [(1, 1, 2), (2, 1, 2), (3, 2, 5)]:
        sq = {fm(lam, fm(a, a)) for a in (a1, a2, a1 ^ a2)}
        span = {0} | sq
        # extend span to order 8
        Z0 = set(span)
        for b in range(1, 16):
            if len(Z0) >= 8: break
            if b not in Z0: Z0 |= {x ^ b for x in Z0}
        Z0 = sorted(Z0); assert len(Z0) == 8
        # all subgroups U of order 4 of Z0 and z outside: take a few
        subs = []
        for x, y in itertools.combinations([b for b in Z0 if b], 2):
            Us = sorted({0, x, y, x ^ y})
            if Us not in subs: subs.append(Us)
        for Us in subs[:4]:
            zel = [b for b in Z0 if b not in Us][0]
            res.append(control("PG(2,16), lam=%d a=(%d,%d) U=%s z=%d" % (lam, a1, a2, Us, zel), 4, 0b10011,
                               [(a1, fm(lam, a1)), (a2, fm(lam, a2))], Z0, Us, zel))
    print("ALL CONTROLS OK:", all(res), res)
