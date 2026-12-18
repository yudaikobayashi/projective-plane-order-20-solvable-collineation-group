# |G| = 400 (G = P x| S, |P| = 25, |S| = 16), regular on the 400 points off l:
# reducing D^{-1} D = 20 + G - N (N = stabiliser of a line m through c, order 20) to G/P = S gives
#   E^{-1} E = 20 + 25 S - 5 W   (E in N[S], coefficient sum 20, W = image of N, order 4).
# Find all such E. Here W is a normal subgroup of S (see notes/order400.md: W <= Phi(S)), and E has sum 5 on each coset of W.
import itertools, sys
import numpy as np
def groups():
    out = {}
    # Z4 x Z4
    el = [(a, b) for a in range(4) for b in range(4)]
    out['Z4xZ4'] = (el, lambda x, y: ((x[0]+y[0]) % 4, (x[1]+y[1]) % 4))
    # Z4 x| Z4: a^4 = b^4 = 1, b a b^-1 = a^-1 ; elements a^i b^j
    out['Z4:Z4'] = (el, lambda x, y: ((x[0] + (y[0] if x[1] % 2 == 0 else -y[0])) % 4, (x[1]+y[1]) % 4))
    # Z16
    out['Z16'] = (list(range(16)), lambda x, y: (x+y) % 16)
    # Q16: x^8 = 1, y^2 = x^4, y x y^-1 = x^-1 ; elements x^i y^j
    el2 = [(i, j) for i in range(8) for j in range(2)]
    def mq(x, y):
        i, j = x; k, l = y
        ii = (i + (k if j == 0 else -k)) % 8
        if j == 1 and l == 1: return ((ii + 4) % 8, 0)
        return (ii, (j + l) % 2)
    out['Q16'] = (el2, mq)
    # further groups of order 16
    el3 = [(i, j) for i in range(8) for j in range(2)]
    out['Z8xZ2'] = (el3, lambda x, y: ((x[0]+y[0]) % 8, (x[1]+y[1]) % 2))
    out['M16'] = (el3, lambda x, y: ((x[0] + y[0]*(5 if x[1] else 1)) % 8, (x[1]+y[1]) % 2))
    return out
def run(name, el, mul):
    n = len(el); idx = {e: i for i, e in enumerate(el)}
    M = [[idx[mul(a, b)] for b in el] for a in el]
    e0 = next(i for i in range(n) if all(M[i][j] == j for j in range(n)))
    inv = [next(j for j in range(n) if M[i][j] == e0) for i in range(n)]
    def order(i):
        o = 1; x = i
        while x != e0: x = M[x][i]; o += 1
        return o
    # normal subgroups W of order 4
    subs = set()
    for a in range(n):
        for b in range(n):
            H = {e0}; fr = [e0]
            while fr:
                x = fr.pop()
                for g in (a, b):
                    y = M[x][g]
                    if y not in H: H.add(y); fr.append(y)
            if len(H) == 4 and all(M[M[g][h]][inv[g]] in H for g in range(n) for h in H): subs.add(frozenset(H))
    comps = [c for c in itertools.product(range(6), repeat=4) if sum(c) == 5]
    res = []
    for W in sorted(subs, key=sorted):
        Wl = sorted(W)
        cos = []; seen = set()
        for g in range(n):
            if g in seen: continue
            c = [M[g][w] for w in Wl]; seen |= set(c); cos.append(c)
        # target: sum_x e[x] e[x g] = 20+25-5 (g=1), 25-5 (g in W\1), 25 (otherwise)
        tgt = np.array([40 if g == e0 else (20 if g in W else 25) for g in range(n)])
        R = np.array([[M[x][g] for x in range(n)] for g in range(n)])  # R[g][x] = x g
        C = np.array(comps, dtype=np.int64)
        cnt = 0
        # plain exhaustive search (56^4): loop over the compositions on cosets 0, 1; cosets 2, 3 in numpy
        A23 = np.zeros((len(comps)**2, n), dtype=np.int64)
        k = 0
        i2, i3 = np.meshgrid(np.arange(len(comps)), np.arange(len(comps)), indexing='ij')
        A23[:, cos[2]] = C[i2.ravel()]; A23[:, cos[3]] = C[i3.ravel()]
        for c0 in comps:
            for c1 in comps:
                base = np.zeros(n, dtype=np.int64); base[cos[0]] = c0; base[cos[1]] = c1
                E = A23 + base
                ok = (E*E).sum(1) == 40
                Es = E[ok]
                if len(Es) == 0: continue
                good = np.ones(len(Es), dtype=bool)
                for g in range(n):
                    if g == e0: continue
                    good &= (Es * Es[:, R[g]]).sum(1) == tgt[g]
                    if not good.any(): break
                cnt += int(good.sum())
                if good.any() and len(res) < 3: res.append((name, Wl, Es[good][0].tolist()))
        iso = 'Z4' if any(order(w) == 4 for w in Wl) else 'Z2^2'
        print(name, ' W =', [el[w] for w in Wl], iso, ' solutions', cnt); sys.stdout.flush()
    return res
G = groups()
allres = []
for name in sys.argv[1:] or ['Z4xZ4', 'Z4:Z4', 'Z16', 'Q16', 'Z8xZ2', 'M16']:
    allres += run(name, *G[name])
for r in allres: print('example', r)
