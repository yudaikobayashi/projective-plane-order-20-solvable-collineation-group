# Control for Lemma Q3 (notes/charparity2.md §3): the discriminant condition for the 2-dimensional orthogonal character (through S3).
# PG(2,p), p = 5, 7, 11, 13, 17; G = subgroups of the monomial group acting on the 3 coordinate points as the full S3; p does not divide |G|.
# Image Hbar in S3 of the stabiliser of each orbit: trivial (N1 orbits), order 2 (N2 orbits, length |O|). r = 2 N1 + N2.
# Claim: r is even (Lemma Q*), and 3^(N1+N2) * prod_{order-2 type} |O| = (-1)^(r/2) * square (mod p). Points and lines.
import itertools, random, sys
random.seed(3)
def run(p, trials):
    vecs = [v for v in itertools.product(range(p), repeat=3) if any(v)]
    def norm(v):
        for a in v:
            if a: ia = pow(a, p - 2, p); return tuple(x * ia % p for x in v)
    pts = sorted(set(norm(v) for v in vecs)); idx = {v: i for i, v in enumerate(pts)}; n = len(pts)
    def mat(A, v): return tuple(sum(A[i][j] * v[j] for j in range(3)) % p for i in range(3))
    def adjT(A):
        c = lambda i, j: (A[(i+1)%3][(j+1)%3]*A[(i+2)%3][(j+2)%3] - A[(i+1)%3][(j+2)%3]*A[(i+2)%3][(j+1)%3]) % p
        return [[c(i, j) for j in range(3)] for i in range(3)]
    E3 = [idx[(1, 0, 0)], idx[(0, 1, 0)], idx[(0, 0, 1)]]
    def perm3(A):
        P = tuple(idx[norm(mat(A, v))] for v in pts)
        return (P, tuple(idx[norm(mat(adjT(A), v))] for v in pts), tuple(E3.index(P[e]) for e in E3))
    sq = set(x * x % p for x in range(1, p))
    def rand_mono(s=None):
        if s is None: s = list(range(3)); random.shuffle(s)
        A = [[0]*3 for _ in range(3)]
        for i in range(3): A[i][s[i]] = random.randrange(1, p)
        return A
    st = {'groups': 0, 'tests': 0, 'bad': 0, 'w1': 0, 'w2': 0}; sizes = set()
    for t in range(trials):
        gens = [perm3(rand_mono([1, 2, 0])), perm3(rand_mono([1, 0, 2]))] + [perm3(rand_mono()) for _ in range(random.choice([0, 0, 1]))]
        e = (tuple(range(n)), tuple(range(n)), (0, 1, 2)); G = {e}; fr = [e]
        mulp = lambda a, b: (tuple(a[0][i] for i in b[0]), tuple(a[1][i] for i in b[1]), tuple(a[2][i] for i in b[2]))
        while fr:
            x = fr.pop()
            for g in gens:
                y = mulp(g, x)
                if y not in G: G.add(y); fr.append(y)
        if len(G) % p == 0: continue
        G = list(G); st['groups'] += 1; sizes.add(len(G))
        for side in (0, 1):
            seen = [False] * n; N1 = N2 = 0; pr = 1
            for y in range(n):
                if seen[y]: continue
                O = set(g[side][y] for g in G)
                for z in O: seen[z] = True
                Hb = set(g[2] for g in G if g[side][y] == y)
                if len(Hb) == 1: N1 += 1
                elif len(Hb) == 2: N2 += 1; pr = pr * len(O) % p
            r = 2 * N1 + N2; st['tests'] += 1
            val = pow(3, N1 + N2, p) * pr % p
            if r % 2 or (val * pow(-1, r // 2, p)) % p not in sq: st['bad'] += 1; print('counterexample', p, len(G), side, N1, N2, pr)
            if val not in sq: st['w1'] += 1                              # the (wrong) condition without the sign
            if (pow(3, N1, p) * pr * pow(-1, r // 2, p)) % p not in sq: st['w2'] += 1      # without 3^N2 (the same if N2 is even)
            if (pr * pow(-1, r // 2, p)) % p not in sq: st['w3'] = st.get('w3', 0) + 1     # the (wrong) condition without 3^N1
    print(f'p = {p}: {st["groups"]} groups (orders {sorted(sizes)[:10]}...{max(sizes, default=0)}), checks {st["tests"]}, failures {st["bad"]}. Comparison: without the sign {st["w1"]} failures, without 3^N1 {st.get("w3", 0)} failures'); sys.stdout.flush()
for p, T in [(5, 300), (7, 300), (11, 200), (13, 150), (17, 80)]: run(p, T)
