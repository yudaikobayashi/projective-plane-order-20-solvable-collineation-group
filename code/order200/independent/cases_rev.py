# Independent re-computation: classify the group cases for |G| = 200, S = Z4 x Z2, up to all of GL(2,5) x Aut(S) x sheet swap, 
# (gen_rev.py then divides the columns (E11, E21) by the symmetries and writes the inputs of lift.exe.) Also checks that the author's 28 cases cover all classes.
import itertools, json, sys, os
S = [(a, b) for a in range(4) for b in range(2)]; sid = {s: i for i, s in enumerate(S)}      # index 2a + b
sadd = lambda x, y: sid[((S[x][0] + S[y][0]) % 4, (S[x][1] + S[y][1]) % 2)]
E0 = sid[(0, 0)]
OMEGA = [sid[(0, 0)], sid[(2, 0)], sid[(0, 1)], sid[(2, 1)]]
AUT = []
for u in range(8):
    for v in range(8):
        f = []
        for (a, b) in S:
            x = E0
            for _ in range(a): x = sadd(x, u)
            for _ in range(b): x = sadd(x, v)
            f.append(x)
        # homomorphism: f(s + t) = f(s) + f(t)
        if len(set(f)) == 8 and all(f[sadd(s, t)] == sadd(f[s], f[t]) for s in range(8) for t in range(8)): AUT.append(tuple(f))
assert len(AUT) == 8
# GL(2,5)
mm = lambda X, Y: ((X[0]*Y[0] + X[1]*Y[2]) % 5, (X[0]*Y[1] + X[1]*Y[3]) % 5, (X[2]*Y[0] + X[3]*Y[2]) % 5, (X[2]*Y[1] + X[3]*Y[3]) % 5)
I2 = (1, 0, 0, 1); MI = (4, 0, 0, 4)
GL = [X for X in itertools.product(range(5), repeat=4) if (X[0]*X[3] - X[1]*X[2]) % 5]
inv = {X: next(Y for Y in GL if mm(X, Y) == I2) for X in GL}
mv = lambda X, v: ((X[0]*v[0] + X[1]*v[1]) % 5, (X[2]*v[0] + X[3]*v[1]) % 5)
LINES = sorted({frozenset(((k*x) % 5, (k*y) % 5) for k in range(5)) for x in range(5) for y in range(5) if (x, y) != (0, 0)}, key=lambda L: sorted(L))
lid = {L: i for i, L in enumerate(LINES)}
movL = lambda X, i: lid[frozenset(mv(X, v) for v in LINES[i])]
def pw(X, n):
    r = I2
    for _ in range(n): r = mm(r, X)
    return r
# homomorphisms S -> GL(2,5): (1,0) -> A (A^4 = I), (0,1) -> B (B^2 = I), AB = BA
HOMS = []
for A in GL:
    if pw(A, 4) != I2: continue
    for B in GL:
        if mm(B, B) != I2 or mm(A, B) != mm(B, A): continue
        HOMS.append(tuple(mm(pw(A, a), pw(B, b)) for (a, b) in S))
def valid(phi, u1, u2):
    om = [phi[s] for s in OMEGA if s != E0]
    if MI in om: return False
    for i in (u1, u2):
        if any(movL(X, i) != i for X in om): return False
    for X in om:
        if X != I2:     # reflection: the eigenline for -1
            Lm = next(i for i in range(6) if all(mv(X, v) == ((-v[0]) % 5, (-v[1]) % 5) for v in LINES[i]))
            if not (u1 == u2 == Lm): return False
    return True
def act(g, t):     # g = (C, alpha, sw), t = (phi, u1, u2)
    C, al, sw = g; phi, u1, u2 = t; Ci = inv[C]
    ali = [None] * 8
    for s in range(8): ali[al[s]] = s
    nphi = tuple(mm(mm(C, phi[ali[s]]), Ci) for s in range(8))
    a, b = movL(C, u1), movL(C, u2)
    return (nphi, b, a) if sw else (nphi, a, b)
GRP = [(C, al, sw) for C in GL for al in AUT for sw in (0, 1)]
def z5_classes():
    trip = [(phi, u1, u2) for phi in HOMS for u1 in range(6) for u2 in range(6) if valid(phi, u1, u2)]
    seen = {}; reps = []
    for t in trip:
        if t in seen: continue
        orb = {act(g, t) for g in GRP}
        for o in orb: seen[o] = len(reps)
        reps.append(min(orb))
    assert all(x in seen for x in trip) and all(valid(*o) for o in seen)
    return trip, reps, seen
# Z25: λ: S -> Z4 (acting as 7^λ), (1,0) -> u, (0,1) -> v (2v = 0)
def z25_classes():
    lams = [tuple((u*a + v*b) % 4 for (a, b) in S) for u in range(4) for v in (0, 2)]
    seen = {}; reps = []
    for l in lams:
        if l in seen: continue
        orb = set()
        for al in AUT:
            ali = [None] * 8
            for s in range(8): ali[al[s]] = s
            orb.add(tuple(l[ali[s]] for s in range(8)))
        for o in orb: seen[o] = len(reps)
        reps.append(min(orb))
    return lams, reps, seen
def author_cases():
    lamA = lambda l, s: (l[0]*S[s][0] + 2*l[1]*S[s][1]) % 4
    lams = [(x, y) for x in range(4) for y in range(2)]
    us = [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)]
    uL = [lid[frozenset(((k*u[0]) % 5, (k*u[1]) % 5) for k in range(5))] for u in us]
    return lamA, lams, us, uL
if __name__ == '__main__':
    trip, reps, seen = z5_classes()
    print('Z5^2: (φ, U1, U2) satisfying the conditions', len(trip), ' classes', len(reps))
    lams, zreps, zseen = z25_classes()
    print('Z25: λ', len(lams), ' classes', len(zreps))
    # map the author's 28 cases (names copied from the output of run200.py count) to classes
    lamA, alams, us, uL = author_cases()
    AZ25 = [(0, 0), (0, 1), (1, 0), (2, 0)]
    AZ5 = [((0,0),(0,0),(1,0),(1,0)), ((0,0),(0,0),(1,0),(0,1)), ((0,0),(0,0),(1,0),(1,1)), ((0,0),(0,0),(1,1),(1,1)), ((0,0),(0,0),(1,1),(1,2)), ((0,0),(0,0),(1,1),(1,4)),
           ((0,0),(0,1),(0,1),(0,1)), ((0,0),(1,0),(0,1),(0,1)), ((0,0),(2,0),(1,0),(1,0)), ((0,0),(2,0),(1,0),(0,1)), ((0,0),(2,0),(1,0),(1,1)), ((0,0),(2,0),(0,1),(0,1)),
           ((0,0),(2,0),(0,1),(1,1)), ((0,0),(2,0),(1,1),(1,1)), ((0,0),(2,0),(1,1),(1,2)), ((0,0),(2,0),(1,1),(1,4)), ((0,1),(2,0),(1,0),(1,0)), ((1,0),(2,0),(1,0),(1,0)),
           ((2,0),(2,0),(1,0),(1,0)), ((2,0),(2,0),(1,0),(0,1)), ((2,0),(2,0),(1,0),(1,1)), ((2,0),(2,0),(1,1),(1,1)), ((2,0),(2,0),(1,1),(1,2)), ((2,0),(2,0),(1,1),(1,4))]
    hitz = set()
    for l in AZ25: hitz.add(zseen[tuple(lamA(l, s) for s in range(8))])
    hit = set(); amap = {}
    for (l1, l2, u1, u2) in AZ5:
        phi = tuple((pow(2, lamA(l1, s), 5), 0, 0, pow(2, lamA(l2, s), 5)) for s in range(8))
        t = (phi, uL[us.index(u1)], uL[us.index(u2)])
        if t not in seen: print('author case not satisfying the conditions / missing:', l1, l2, u1, u2, valid(*t)); continue
        hit.add(seen[t]); amap[(l1, l2, u1, u2)] = seen[t]
    print('classes covered by the author\'s 4 Z25 cases', len(hitz), '/', len(zreps), ' classes covered by the author\'s 24 Z5^2 cases', len(hit), '/', len(reps))
    print('author -> class:', amap)
    json.dump({'z5': [[list(map(list, r[0])), r[1], r[2]] for r in reps], 'z25': [list(r) for r in zreps]}, open('classes.json', 'w'))
