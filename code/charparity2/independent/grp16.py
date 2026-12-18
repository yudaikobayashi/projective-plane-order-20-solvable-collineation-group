# Independent re-check of Proposition 14.1 (notes/charparity2.md §2). Builds the 14 groups of order 16 from scratch and checks
#  (1) that the 14 are pairwise non-isomorphic (invariants), (2) which have at most 3 involutions,
#  (3) whether Omega(S) <= Phi(S), (4) whether some action on the plane survives the parity of Lemma Q*(a) (r_chi computed from character sums).
import ctypes, itertools
try: ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass

def make(name, elems, mul):
    E = list(elems); ix = {e: i for i, e in enumerate(E)}; n = len(E)
    T = [[ix[mul(a, b)] for b in E] for a in E]
    e = [i for i in range(n) if all(T[i][j] == j for j in range(n))][0]
    assert n == 16
    for a, b, c in itertools.product(range(n), repeat=3):   # associativity (all triples)
        assert T[T[a][b]][c] == T[a][T[b][c]], name
    inv = [next(j for j in range(n) if T[i][j] == e) for i in range(n)]
    return dict(name=name, n=n, T=T, e=e, inv=inv)

def cyc(*ms):
    return itertools.product(*[range(m) for m in ms]), (lambda a, b: tuple((x + y) % m for x, y, m in zip(a, b, ms)))
def semi(m, k, u):   # Z_m x| Z_k, y x y^-1 = x^u
    return itertools.product(range(m), range(k)), (lambda a, b: ((a[0] + pow(u, a[1], m) * b[0]) % m, (a[1] + b[1]) % k))
def dicyc(m):        # generalised quaternion (dicyclic) of order 4m: a^(2m)=1, x^2=a^m, x a x^-1 = a^-1
    M = 2 * m
    def mul(a, b):
        i, j = a; k, l = b
        if j == 0: return ((i + k) % M, l)
        if l == 0: return ((i - k) % M, 1)
        return ((i - k + m) % M, 0)
    return itertools.product(range(M), range(2)), mul
def prod(A, B):
    (ea, ma), (eb, mb) = A, B
    ea, eb = list(ea), list(eb)
    return [(x, y) for x in ea for y in eb], (lambda a, b: (ma(a[0], b[0]), mb(a[1], b[1])))
def matgrp(gens, p):
    def mm(A, B): return tuple(tuple(sum(A[i][t] * B[t][j] for t in range(2)) % p for j in range(2)) for i in range(2))
    I = ((1, 0), (0, 1)); G = {I}; fr = [I]
    while fr:
        x = fr.pop()
        for g in gens:
            y = mm(g, x)
            if y not in G: G.add(y); fr.append(y)
    return G, mm
def z22z4():         # Z2^2 x| Z4, the generator swaps the coordinates (SmallGroup(16,3))
    def act(j, v): return (v[1], v[0]) if j % 2 else v
    def mul(a, b):
        v, j = a; w, l = b; w2 = act(j, w)
        return (((v[0] + w2[0]) % 2, (v[1] + w2[1]) % 2), (j + l) % 4)
    return [((x, y), j) for x in range(2) for y in range(2) for j in range(4)], mul

groups = []
groups.append(make('Z16', *cyc(16)))
groups.append(make('Z8xZ2', *cyc(8, 2)))
groups.append(make('Z4xZ4', *cyc(4, 4)))
groups.append(make('Z4xZ2xZ2', *cyc(4, 2, 2)))
groups.append(make('Z2^4', *cyc(2, 2, 2, 2)))
groups.append(make('D8xZ2', *prod(semi(4, 2, 3), cyc(2))))
groups.append(make('Q8xZ2', *prod(dicyc(2), cyc(2))))
groups.append(make('D16', *semi(8, 2, 7)))
groups.append(make('SD16', *semi(8, 2, 3)))
groups.append(make('Q16', *dicyc(4)))
groups.append(make('M16', *semi(8, 2, 5)))
groups.append(make('Z4:Z4', *semi(4, 4, 3)))
groups.append(make('Z2^2:Z4', *z22z4()))
P5 = matgrp([((0, 1), (1, 0)), ((1, 0), (0, 4)), ((2, 0), (0, 2))], 5)   # Pauli group = Z4 o D8 (i = 2 in F_5)
groups.append(make('Z4oD8', *P5))

def order(G, a):
    k, x = 1, a
    while x != G['e']: x = G['T'][x][a]; k += 1
    return k
def gen(G, S):
    H = {G['e']} | set(S); fr = list(H)
    while fr:
        x = fr.pop()
        for s in list(H):
            for y in (G['T'][x][s], G['T'][s][x]):
                if y not in H: H.add(y); fr.append(y)
    return frozenset(H)
def invariants(G):
    T, n = G['T'], G['n']
    ab = all(T[a][b] == T[b][a] for a in range(n) for b in range(n))
    ords = tuple(sorted(order(G, a) for a in range(n)))
    Z = [a for a in range(n) if all(T[a][b] == T[b][a] for b in range(n))]
    expZ = max(order(G, a) for a in Z)
    Phi = gen(G, [T[a][a] for a in range(n)])
    D = gen(G, [T[T[a][b]][T[G['inv'][a]][G['inv'][b]]] for a in range(n) for b in range(n)])
    return (ab, ords, len(Z), expZ, len(Phi), len(D))
inv = [invariants(G) for G in groups]
assert len(set(inv)) == 14, 'non-isomorphism check failed'
print('the 14 groups are distinguished by invariants (abelian, order distribution, |Z|, exp Z, |Phi|, |G\'|)')

def subgroups(G):
    n = G['n']; S = set()
    for a in range(n):
        for b in range(n): S.add(gen(G, [a, b]))
    return S
for G in groups:
    T, n, e = G['T'], G['n'], G['e']
    invol = [a for a in range(n) if a != e and T[a][a] == e]
    if len(invol) > 3:
        print(f"{G['name']:9s} involutions {len(invol):2d} -> excluded (more than 3 involutions)"); continue
    Om = gen(G, invol); Phi = gen(G, [T[a][a] for a in range(n)])
    subs = subgroups(G)
    maxl = [H for H in subs if len(H) == 8]                     # index 2 = kernels of the characters of order 2
    # candidate stabilisers of orbits on l minus {C}: subgroups containing Omega (representatives of conjugacy classes)
    def conj(H, g): return frozenset(T[T[g][h]][G['inv'][g]] for h in H)
    reps = []
    for H in sorted(subs, key=len):
        if Om <= H and not any(conj(H, g) in reps for g in range(n)): reps.append(H)
    reps = [H for H in reps if 16 // len(H) <= 20]
    # enumerate all multisets with sum [S:H] = 20 for the 20 points, and for each character chi of order 2
    # compute r_chi = (1/16) sum_g chi(g) fix(g) directly, points = (25 regular orbits) + C + the chosen orbits
    lens = [16 // len(H) for H in reps]
    def fixcount(H, g):   # fixed points of g on S/H
        cos = {frozenset(T[x][h] for h in H) for x in range(n)}
        return sum(1 for c in cos if frozenset(T[g][x] for x in c) == c)
    fx = [[fixcount(H, g) for g in range(n)] for H in reps]
    st = {'ok': 0, 'tot': 0, 'ex': None}
    def rec(i, rem, cnt):
        if i == len(reps):
            if rem: return
            st['tot'] += 1
            fix = [(400 if g == e else 0) + 1 + sum(c * fx[j][g] for j, c in enumerate(cnt)) for g in range(n)]
            good = True
            for K in maxl:
                s = sum((1 if g in K else -1) * fix[g] for g in range(n))
                assert s % 16 == 0
                if (s // 16) % 2: good = False
            if good:
                st['ok'] += 1
                if st['ex'] is None: st['ex'] = list(cnt)
            return
        for c in range(rem // lens[i] + 1): rec(i + 1, rem - c * lens[i], cnt + [c])
    rec(0, 20, []); ok, tot, ex = st['ok'], st['tot'], st['ex']
    print(f"{G['name']:9s} involutions {len(invol)}, |Omega| = {len(Om)}, |Phi| = {len(Phi)}, Omega <= Phi: {Om <= Phi}. "
          f"of {tot} orbit shapes on l minus C, r_chi even for all characters of order 2: {ok}"
          + (f" (example: stabiliser orders {[len(H) for H in reps]}, numbers {ex})" if ex else ''))
