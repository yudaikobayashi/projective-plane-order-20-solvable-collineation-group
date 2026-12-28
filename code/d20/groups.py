# groups.py -- build small groups (mult table, identity = 0) and Aut(G) by brute force.
# Output groups/<name in lower case>.txt :  n  /  n lines of mul row  /  naut  /  naut lines of permutation (alpha(x) for x=0..n-1)
import itertools, sys, os

def closure(gens, mul, e):
    els = [e]; seen = {e}; i = 0
    while i < len(els):
        for g in gens:
            h = mul(els[i], g)
            if h not in seen: seen.add(h); els.append(h)
        i += 1
    return els

def cyc(n): return [(i,) for i in range(n)], (lambda a, b: ((a[0] + b[0]) % n,)), (0,)

def prod(*fs):
    def mul(a, b): return tuple(x for k, f in enumerate(fs) for x in f[1](a[k], b[k]))
    # elements of product: tuples of tuples flattened per factor -> keep nested
    els = list(itertools.product(*[f[0] for f in fs]))
    e = tuple(f[2] for f in fs)
    mul2 = lambda a, b: tuple(fs[k][1](a[k], b[k]) for k in range(len(fs)))
    return els, mul2, e

def dihedral(m):  # order 2m, (k, s): r^k s^s
    els = [(k, s) for s in range(2) for k in range(m)]
    def mul(a, b):
        k1, s1 = a; k2, s2 = b
        return (((k1 + (k2 if s1 == 0 else -k2)) % m), s1 ^ s2)
    return els, mul, (0, 0)

def dicyclic(m):  # order 4m: <a,x | a^{2m}=1, x^2=a^m, x a x^-1 = a^-1>, elements (k,s)=a^k x^s
    els = [(k, s) for s in range(2) for k in range(2 * m)]
    def mul(a, b):
        k1, s1 = a; k2, s2 = b
        if s1 == 0: return ((k1 + k2) % (2 * m), s2)
        # a^k1 x a^k2 x^s2 = a^(k1-k2) x^(1+s2)
        k = (k1 - k2) % (2 * m)
        if s2 == 0: return (k, 1)
        return ((k + m) % (2 * m), 0)  # x^2 = a^m
    return els, mul, (0, 0)

def perm_group(gens):
    n = len(gens[0]); e = tuple(range(n))
    mul = lambda a, b: tuple(a[b[i]] for i in range(n))  # a∘b
    els = closure(gens, mul, e)
    return els, mul, e

def frob(p, k):  # Z_p ⋊ Z_k, k | p-1 : (a,b) with x -> g^b x + a
    g = next(g for g in range(2, p) if all(pow(g, (p - 1) // q, p) != 1 for q in range(2, p) if (p - 1) % q == 0 and all(q % r for r in range(2, q))))
    h = pow(g, (p - 1) // k, p)
    els = [(a, b) for b in range(k) for a in range(p)]
    def mul(x, y):  # (a1,b1)(a2,b2): z -> h^b1 (h^b2 z + a2) + a1
        a1, b1 = x; a2, b2 = y
        return ((a1 + pow(h, b1, p) * a2) % p, (b1 + b2) % k)
    return els, mul, (0, 0)

def build(spec):
    els, mul, e = spec
    els = [e] + [x for x in els if x != e]
    idx = {x: i for i, x in enumerate(els)}
    n = len(els)
    T = [[idx[mul(a, b)] for b in els] for a in els]
    # associativity + identity check
    for a in range(n):
        assert T[0][a] == a and T[a][0] == a
    for a in range(n):
        for b in range(n):
            ab = T[a][b]
            for c in range(n):
                assert T[ab][c] == T[a][T[b][c]]
    return T

def order(T, a):
    k, x = 1, a
    while x != 0: x = T[x][a]; k += 1
    return k

def gens_of(T):
    n = len(T); best = None
    # greedy small generating set
    gens = []; cur = {0}
    def span(gs):
        els = [0]; s = {0}; i = 0
        while i < len(els):
            for g in gs:
                h = T[els[i]][g]
                if h not in s: s.add(h); els.append(h)
            i += 1
        return s
    while len(cur) < n:
        g = max((x for x in range(n) if x not in cur), key=lambda x: len(span(gens + [x])))
        gens.append(g); cur = span(gens)
    return gens

def automorphisms(T):
    n = len(T); gens = gens_of(T)
    # words: express every element as product of gens via BFS
    word = {0: []}; q = [0]
    for x in q:
        for i, g in enumerate(gens):
            y = T[x][g]
            if y not in word: word[y] = word[x] + [i]; q.append(y)
    ords = [order(T, g) for g in gens]
    auts = []
    cands = [[y for y in range(n) if order(T, y) == ords[i]] for i in range(len(gens))]
    for imgs in itertools.product(*cands):
        f = [0] * n
        for x in range(n):
            v = 0
            for i in word[x]: v = T[v][imgs[i]]
            f[x] = v
        if len(set(f)) != n: continue
        ok = all(f[T[a][b]] == T[f[a]][f[b]] for a in range(n) for b in range(n))
        if ok: auts.append(f)
    return auts

GROUPS = {
    'Z5': lambda: cyc(5), 'Z7': lambda: cyc(7), 'Z9': lambda: cyc(9), 'Z11': lambda: cyc(11), 'Z13': lambda: cyc(13),
    'Z15': lambda: cyc(15),
    'Z2x2': lambda: prod(cyc(2), cyc(2)), 'Z2x2x2': lambda: prod(cyc(2), cyc(2), cyc(2)), 'Z3x3': lambda: prod(cyc(3), cyc(3)),
    'Z2x4': lambda: prod(cyc(2), cyc(4)), 'D8': lambda: dihedral(4), 'Q8': lambda: dicyclic(2),
    'Z2x6': lambda: prod(cyc(2), cyc(6)), 'D12': lambda: dihedral(6),
    'A4': lambda: perm_group([(1, 2, 0, 3), (1, 0, 3, 2)]),
    'Z2x2x2x2': lambda: prod(cyc(2), cyc(2), cyc(2), cyc(2)), 'Z4x4': lambda: prod(cyc(4), cyc(4)), 'Z2x8': lambda: prod(cyc(2), cyc(8)),
    'Z2x2x4': lambda: prod(cyc(2), cyc(2), cyc(4)), 'D16': lambda: dihedral(8), 'Z2xD8': lambda: prod(cyc(2), dihedral(4)),
    'Z2x2x5': lambda: prod(cyc(2), cyc(2), cyc(5)), 'D20': lambda: dihedral(10),
    'Z20': lambda: cyc(20), 'Dic5': lambda: dicyclic(5), 'F20': lambda: frob(5, 4),
    'Z2x2x3': lambda: prod(cyc(2), cyc(2), cyc(3)),
}

if __name__ == '__main__':
    os.makedirs('groups', exist_ok=True)
    for name in (sys.argv[1:] or GROUPS):
        T = build(GROUPS[name]()); A = automorphisms(T)
        with open(f'groups/{name.lower()}.txt', 'w') as f:
            f.write(f'{len(T)}\n')
            for r in T: f.write(' '.join(map(str, r)) + '\n')
            f.write(f'{len(A)}\n')
            for a in A: f.write(' '.join(map(str, a)) + '\n')
        print(name, 'n=', len(T), '|Aut|=', len(A), 'abelian=', all(T[a][b] == T[b][a] for a in range(len(T)) for b in range(len(T))))
