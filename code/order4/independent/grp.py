# Independent re-check: small group helpers (written from scratch).
import itertools

def make_group(elems, mul):
    """elems: list of hashable; mul(a,b)->elem. Returns (N, table, inv, idx)."""
    idx = {e: i for i, e in enumerate(elems)}
    N = len(elems)
    tab = [[idx[mul(a, b)] for b in elems] for a in elems]
    e = [i for i in range(N) if all(tab[i][j] == j for j in range(N))][0]
    assert e == 0
    inv = [[j for j in range(N) if tab[i][j] == 0][0] for i in range(N)]
    return N, tab, inv, idx

def Z4xZ4():
    el = [(a, b) for a in range(4) for b in range(4)]
    return make_group(el, lambda p, q: ((p[0]+q[0]) % 4, (p[1]+q[1]) % 4))

def Z4sZ4():
    # x^a y^b, y x y^-1 = x^-1  => y^b x^c = x^{(-1)^b c} y^b
    el = [(a, b) for a in range(4) for b in range(4)]
    def mul(p, q):
        a, b = p; c, d = q
        s = c if b % 2 == 0 else (-c) % 4
        return ((a+s) % 4, (b+d) % 4)
    return make_group(el, mul)

def Z2xZ10():
    el = [(a, b) for a in range(2) for b in range(10)]
    return make_group(el, lambda p, q: ((p[0]+q[0]) % 2, (p[1]+q[1]) % 10))

def D20():
    # r^a s^b, r^10 = s^2 = 1, s r s = r^-1
    el = [(a, b) for b in range(2) for a in range(10)]
    def mul(p, q):
        a, b = p; c, d = q
        s = c if b == 0 else (-c) % 10
        return ((a+s) % 10, (b+d) % 2)
    return make_group(el, mul)

def check_group(N, tab):
    for a in range(N):
        for b in range(N):
            for c in range(N):
                assert tab[tab[a][b]][c] == tab[a][tab[b][c]]

def order(N, tab, g):
    k, x = 1, g
    while x != 0:
        x = tab[x][g]; k += 1
    return k

def automorphisms(N, tab):
    """All automorphisms as permutation lists, by brute force over images of a generating set."""
    # find a small generating set greedily
    gens = []
    sub = {0}
    def closure(gs):
        S = {0}
        frontier = [0]
        while frontier:
            x = frontier.pop()
            for g in gs:
                y = tab[x][g]
                if y not in S:
                    S.add(y); frontier.append(y)
        return S
    for g in sorted(range(N), key=lambda g: -order(N, tab, g)):
        if g not in sub:
            gens.append(g); sub = closure(gens)
        if len(sub) == N:
            break
    # words: express every element as product of gens via BFS
    word = {0: []}
    frontier = [0]
    while frontier:
        x = frontier.pop(0)
        for gi, g in enumerate(gens):
            y = tab[x][g]
            if y not in word:
                word[y] = word[x] + [gi]; frontier.append(y)
    auts = []
    ords = [order(N, tab, g) for g in range(N)]
    for imgs in itertools.product(range(N), repeat=len(gens)):
        if any(ords[imgs[i]] != ords[gens[i]] for i in range(len(gens))):
            continue
        phi = [0]*N
        for x, w in word.items():
            v = 0
            for gi in w:
                v = tab[v][imgs[gi]]
            phi[x] = v
        if len(set(phi)) != N:
            continue
        if all(phi[tab[a][b]] == tab[phi[a]][phi[b]] for a in range(N) for b in range(N)):
            auts.append(phi)
    return auts
