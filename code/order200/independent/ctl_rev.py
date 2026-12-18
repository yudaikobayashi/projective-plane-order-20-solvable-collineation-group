# Control (independent re-computation): the affine part of PG(2,q), G_f = {(x,y) -> (x + f(d) y + b, y + d)}, 
# H = {d in V} (V an additive subgroup of index 2). H has 2 orbits on the affine points and 2 on the lines not through c (the horizontal direction); N_1 = N_2.
# (1) Do the four equations of notes/order200.md §2 hold in Z[H] (including non-abelian H)? (2) With the image E modulo a central K, does lift.exe find solutions?
import itertools, subprocess, sys, random, os
def gf(q):
    poly = {4: 0b111, 8: 0b1011, 16: 0b10011}[q]; m = q.bit_length() - 1
    def mulf(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1; a <<= 1
            if a & q: a ^= poly
        return r
    return mulf
def run(q, fname, Kbits, outname):
    mf = gf(q)
    f = {'id': lambda d: d, 'sq': lambda d: mf(d, d), 'zero': lambda d: 0}[fname]
    V = [d for d in range(q) if d & 1 == 0]
    pts = [(x, y) for x in range(q) for y in range(q)]; pidx = {p: i for i, p in enumerate(pts)}
    H = [(b, d) for b in range(q) for d in V]
    perm = [tuple(pidx[(x ^ mf(f(d), y) ^ b, y ^ d)] for (x, y) in pts) for (b, d) in H]
    pi = {p: i for i, p in enumerate(perm)}
    if len(pi) != len(H): print(q, fname, 'H is not injective'); return
    hN = len(H)
    mul = [[pi[tuple(perm[a][perm[b][t]] for t in range(len(pts)))] for b in range(hN)] for a in range(hN)]   # (ab)(P) = a(b(P))
    e = next(i for i in range(hN) if all(mul[i][j] == j for j in range(hN)))
    inv = [next(j for j in range(hN) if mul[i][j] == e) for i in range(hN)]
    act = lambda h, p: perm[h][p]
    x1 = pidx[(0, 0)]; x2 = pidx[(0, 1)]    # y=1 is outside V
    xs = [x1, x2]
    line = lambda m, k: frozenset(pidx[(mf(m, y) ^ k, y)] for y in range(q))     # x = m y + k
    L1 = line(0, 0)
    imgs = lambda L: {frozenset(act(h, p) for p in L) for h in range(hN)}
    O1 = imgs(L1)
    m2 = next(m for m in range(q) if line(m, 0) not in O1); L2 = line(m2, 0)
    Ls = [L1, L2]
    D = [[[h for h in range(hN) if act(h, xs[i]) in Ls[j]] for j in range(2)] for i in range(2)]
    hl = lambda p: frozenset(pidx[(x, pts[p][1])] for x in range(q))      # horizontal lines
    N = [[h for h in range(hN) if frozenset(act(h, p) for p in hl(xs[i])) == hl(xs[i])] for i in range(2)]
    pl = lambda L: [h for h in range(hN) if frozenset(act(h, p) for p in L) in {L}]   # stabiliser of a line (trivial if regular)
    # N'_j: stabiliser of the point L_j ∩ l (direction m) = elements mapping lines of slope m to lines of slope m
    slope = lambda L: next(m for m in range(q) if any(line(m, k) == L for k in range(q)))
    Np = [[h for h in range(hN) if slope(frozenset(act(h, p) for p in Ls[j])) == slope(Ls[j])] for j in range(2)]
    def grp(X, Y, kind):   # kind 'R': X^{-1}Y, 'L': X Y^{-1}
        c = [0] * hN
        for a in X:
            for b in Y: c[mul[inv[a]][b] if kind == 'R' else mul[a][inv[b]]] += 1
        return c
    def target(Nn):
        return [1 + (q // 2 * 2 - 1 if h == e else 0) - (1 if h in Nn else 0) + (1 if h == e else 0) * 0 for h in range(hN)]
    ok = True
    for i in range(2):
        s = [a + b for a, b in zip(grp(D[i][0], D[i][0], 'R'), grp(D[i][1], D[i][1], 'R'))]
        t = [(q if h == e else 1 - (1 if h in N[i] else 0)) for h in range(hN)]
        ok &= s == t
    s = [a + b for a, b in zip(grp(D[0][0], D[1][0], 'R'), grp(D[0][1], D[1][1], 'R'))]; ok &= s == [1] * hN
    for j in range(2):
        s = [a + b for a, b in zip(grp(D[0][j], D[0][j], 'L'), grp(D[1][j], D[1][j], 'L'))]
        t = [(q if h == e else 1 - (1 if h in Np[j] else 0)) for h in range(hN)]
        ok &= s == t
    s = [a + b for a, b in zip(grp(D[0][0], D[0][1], 'L'), grp(D[1][0], D[1][1], 'L'))]; ok &= s == [1] * hN
    abel = all(mul[a][b] == mul[b][a] for a in range(hN) for b in range(hN))
    sizes = [len(D[i][j]) for i in range(2) for j in range(2)]
    print(f'q={q} f={fname} |H|={hN} abelian={abel} |D_ij|={sizes} |N_i|={[len(n) for n in N]} |N\'_j|={[len(n) for n in Np]} N_1=N_2:{set(N[0])==set(N[1])} 4eq:{ok}')
    # quotient: K = {(b,0) : b only in the top bits} (central)
    Kel = [pi[perm[H.index((b, 0))]] for b in range(q) if b >> Kbits == 0] if Kbits >= 0 else [e]
    Kset = set(Kel); cls = {}; qm = [0] * hN
    for h in range(hN):
        key = frozenset(mul[h][k] for k in Kel)
        if key not in cls: cls[key] = len(cls)
        qm[h] = cls[key]
    Qn = len(cls)
    # normalise to 1 ∈ D_11 (multiply by h^{-1} on the left)
    h0 = D[0][0][0]; D11 = [mul[inv[h0]][x] for x in D[0][0]]; D21 = [mul[inv[h0]][x] for x in D[1][0]]
    E1 = [0] * Qn; E2 = [0] * Qn
    for x in D11: E1[qm[x]] += 1
    for x in D21: E2[qm[x]] += 1
    with open(outname, 'w') as fo:
        fo.write(f'{hN} {len(N[0])}\n' + '\n'.join(' '.join(map(str, r)) for r in mul) + '\n')
        for i in range(2): fo.write(' '.join(map(str, N[i])) + '\n')
        fo.write(f'{Qn}\n' + ' '.join(map(str, qm)) + '\n' + ' '.join(map(str, E1)) + '\n' + ' '.join(map(str, E2)) + '\n')
    r = subprocess.run(['./lift.exe', outname, '0'], capture_output=True, text=True, creationflags=(0x40 if os.name == 'nt' else 0)).stdout.strip().split('\n')
    print('   quotient order', Qn, ' lift:', r[-1])
    return r
for q in (4, 8, 16):
    for fn in ('id', 'sq', 'zero'):
        for kb in ((-1, 1) if q < 16 else (1, 2, 3)):
            try: run(q, fn, kb, f'ctl_{q}_{fn}_{kb}.txt')
            except Exception as ex: print(q, fn, kb, 'error', ex)
