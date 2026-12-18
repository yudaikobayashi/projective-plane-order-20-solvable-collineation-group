# Independent recomputation: groups of order 16 as monomial matrices over mu_8; writes their multiplication tables.
import itertools, sys
def mono_mul(A, B):
    # monomial matrix = (perm, exps): the non-zero entry of column j is in row perm[j], with value zeta^exps[j]
    pa, ea = A; pb, eb = B
    n = len(pa)
    # (AB) e_j = A (ζ^eb[j] e_{pb[j]}) = ζ^(eb[j]+ea[pb[j]]) e_{pa[pb[j]]}
    return (tuple(pa[pb[j]] for j in range(n)), tuple((eb[j] + ea[pb[j]]) % 8 for j in range(n)))
def diag(*e): return (tuple(range(len(e))), tuple(x % 8 for x in e))
def perm(p, e): return (tuple(p), tuple(x % 8 for x in e))
def close(gens):
    n = len(gens[0][0]); I = (tuple(range(n)), (0,) * n)
    el = [I]; S = {I}; i = 0
    while i < len(el):
        for g in gens:
            y = mono_mul(el[i], g)
            if y not in S: S.add(y); el.append(y)
        i += 1
    return el
GENS = {
 'Z16':   [perm((1, 0), (0, 1))],                      # col 0 -> row 1 value 1, col 1 -> row 0 value zeta: square = zeta I
 'Z4xZ4': [diag(2, 0), diag(0, 2)],
 'Z8xZ2': [diag(1, 0), diag(0, 4)],
 'Z4sZ4': [diag(2, 6, 0), perm((1, 0, 2), (0, 0, 2))],
 'M16':   [diag(1, 5), perm((1, 0), (0, 0))],
 'Q16':   [diag(1, 7), perm((1, 0), (0, 4))],
 'Z2xQ8': [diag(2, 6, 0), perm((1, 0, 2), (0, 4, 0)), diag(0, 0, 4)],
}
def table(name):
    el = close(GENS[name]); assert len(el) == 16, (name, len(el))
    idx = {e: i for i, e in enumerate(el)}
    M = [[idx[mono_mul(a, b)] for b in el] for a in el]
    return M
def invariants(M):
    n = len(M); e = 0
    def order(x):
        o, y = 1, x
        while y != e: y = M[y][x]; o += 1
        return o
    od = {}
    for x in range(n): od[order(x)] = od.get(order(x), 0) + 1
    ab = all(M[a][b] == M[b][a] for a in range(n) for b in range(n))
    sq = {M[x][x] for x in range(n)}
    # Phi = <squares, commutators> (for a 2-group, <squares> suffices)
    H = {e}; fr = [e]
    while fr:
        x = fr.pop()
        for g in sq:
            y = M[x][g]
            if y not in H: H.add(y); fr.append(y)
    return dict(sorted(od.items())), ab, len(H), sorted(H)
if __name__ == '__main__':
    for nm in GENS:
        M = table(nm); od, ab, ph, H = invariants(M)
        print(nm, od, 'abelian' if ab else 'nonabelian', '|Phi|=', ph)
        with open(f'S_{nm}.txt', 'w') as f:
            f.write('16\n' + '\n'.join(' '.join(map(str, r)) for r in M) + '\n')
