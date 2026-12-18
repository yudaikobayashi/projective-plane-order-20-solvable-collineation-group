# Independent recomputation: the (G, N, E) for |G| = 400, S = Z4 x Z4, counted from all phi without assuming diagonalisation.
# phi: S -> Aut(P), all of them (P = Z25: units mod 25; P = Z5^2: commuting pairs (A, B) in GL(2,5) with A^4 = B^4 = I).
# Identification: (alpha in GL(2,Z4), g in Aut(P)) maps (phi, U, E) -> (c_g phi alpha^{-1}, gU, E o alpha^{-1}); translations of E.
import itertools, json, sys
from grp16 import close, GENS
# --- E (the 2048 solutions for Z4xZ4) in additive coordinates (a, b)
el = close(GENS['Z4xZ4']); coord = [((e[1][0] // 2) % 4, (e[1][1] // 2) % 4) for e in el]
Sel = [(a, b) for a in range(4) for b in range(4)]; sid = {s: i for i, s in enumerate(Sel)}
Es = []
for l in open('Esol_Z4xZ4.txt'):
    v = list(map(int, l.split()[:16])); F = [0] * 16
    for i in range(16): F[sid[coord[i]]] = v[i]
    Es.append(tuple(F))
assert len(Es) == 2048
Eset = set(Es)
add = lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 4)
AutS = [M for M in itertools.product(range(4), repeat=4) if (M[0] * M[3] - M[1] * M[2]) % 2]
app = lambda M, s: ((M[0] * s[0] + M[1] * s[1]) % 4, (M[2] * s[0] + M[3] * s[1]) % 4)
def Minv(M):
    for N in AutS:
        if all(app(M, app(N, s)) == s for s in ((1, 0), (0, 1))): return N
def Etrans(E): # representative of the translation class
    return min(tuple(E[sid[add(s, t)]] for s in Sel) for t in Sel)
def Ealpha(E, M):   # E o alpha^{-1}: new F(alpha s) = E(s)
    F = [0] * 16
    for s in Sel: F[sid[app(M, s)]] = E[sid[s]]
    return tuple(F)
Ecls = sorted({Etrans(E) for E in Es}); print('translation classes of E:', len(Ecls))
Eci = {E: i for i, E in enumerate(Ecls)}
assert all(Ealpha(E, M) in Eset for E in Es for M in AutS[:5])
EA = {M: [Eci[Etrans(Ealpha(E, M))] for E in Ecls] for M in AutS}
# ---- matrices mod 5
def mm(A, B, p=5): return ((A[0]*B[0]+A[1]*B[2]) % p, (A[0]*B[1]+A[1]*B[3]) % p, (A[2]*B[0]+A[3]*B[2]) % p, (A[2]*B[1]+A[3]*B[3]) % p)
I2 = (1, 0, 0, 1)
GL5 = [A for A in itertools.product(range(5), repeat=4) if (A[0]*A[3]-A[1]*A[2]) % 5]
def mpow(A, k):
    R = I2
    for _ in range(k): R = mm(R, A)
    return R
def minv(A):
    for B in GL5:
        if mm(A, B) == I2: return B
GLinv = {A: minv(A) for A in GL5}
ord4 = [A for A in GL5 if mpow(A, 4) == I2]
lines = []
for v in [(1, 0), (0, 1), (1, 1), (1, 2), (1, 3), (1, 4)]:
    lines.append(frozenset(((k * v[0]) % 5, (k * v[1]) % 5) for k in range(5)))
def Lapp(A, L): return lines.index(frozenset(((A[0]*x+A[1]*y) % 5, (A[2]*x+A[3]*y) % 5) for x, y in L))
out = {}
# ===== P = Z25
units4 = [u for u in range(1, 25) if u % 5 and pow(u, 4, 25) == 1]
assert sorted(units4) == [1, 7, 18, 24]
phis = [(a, b) for a in units4 for b in units4]    # φ(e1) = a, φ(e2) = b
def phi25(ph, s): return pow(ph[0], s[0], 25) * pow(ph[1], s[1], 25) % 25
def phi25_alpha(ph, M):   # ψ = φ∘α^{-1}
    Mi = Minv(M); return (phi25(ph, app(Mi, (1, 0))), phi25(ph, app(Mi, (0, 1))))
triples = set(); orbs = []
for ph in phis:
    for e in range(len(Ecls)): triples.add((ph, 0, e))
seen = set(); cnt_pairs = set(); res25 = []
for t in sorted(triples):
    if t in seen: continue
    orb = {t}; fr = [t]
    while fr:
        ph, u, e = fr.pop()
        for M in AutS:
            y = (phi25_alpha(ph, M), 0, EA[M][e])
            if y not in orb: orb.add(y); fr.append(y)
    seen |= orb; res25.append(t)
pair25 = set()
for ph in phis:
    pair25.add(min(phi25_alpha(ph, M) for M in AutS))
print('Z25: (G,N) classes', len(pair25), ' (G,N,E) classes', len(res25))
# ===== P = Z5^2
phis2 = [(A, B) for A in ord4 for B in ord4 if mm(A, B) == mm(B, A)]
print('Z5^2: number of commuting (A,B)', len(phis2))
def phi2(ph, s): return mm(mpow(ph[0], s[0]), mpow(ph[1], s[1]))
Om = [(0, 0), (2, 0), (0, 2), (2, 2)]
def okU(ph, u): return all(Lapp(phi2(ph, w), lines[u]) == u for w in Om)
Minvs = {M: Minv(M) for M in AutS}
def act(ph, M, g):
    Mi = Minvs[M]; gi = GLinv[g]
    return tuple(mm(mm(g, phi2(ph, app(Mi, s))), gi) for s in ((1, 0), (0, 1)))
phidx = {ph: i for i, ph in enumerate(phis2)}
# first the orbits of phi; for each orbit, divide (U, E) by the stabiliser of the representative
seenphi = set(); res2 = []; pairs2 = 0
for ph in phis2:
    if ph in seenphi: continue
    orb = {ph: (None, None)}; fr = [ph]
    # the orbit is built from generators only (BFS over the whole group is slow)
    gensA = [M for M in AutS if M in ((0, 1, 1, 0), (1, 1, 0, 1), (3, 0, 0, 1), (1, 0, 0, 3), (1, 0, 1, 1))]
    gensG = [(0, 1, 1, 0), (2, 0, 0, 1), (1, 1, 0, 1), (1, 0, 0, 2)]
    while fr:
        x = fr.pop()
        for M in gensA: 
            y = act(x, M, I2)
            if y not in orb: orb[y] = 1; fr.append(y)
        for g in gensG:
            y = act(x, (1, 0, 0, 1), g)
            if y not in orb: orb[y] = 1; fr.append(y)
    seenphi |= set(orb)
    stab = [(M, g) for M in AutS for g in GL5 if act(ph, M, g) == ph]
    Us = [u for u in range(6) if okU(ph, u)]
    # classes of U
    left = set(Us); 
    while left:
        u0 = min(left); ou = {u0}; fr = [u0]
        while fr:
            u = fr.pop()
            for M, g in stab:
                v = Lapp(g, lines[u])
                if v not in ou: ou.add(v); fr.append(v)
        left -= ou; pairs2 += 1
    # classes of (U, E)
    left = {(u, e) for u in Us for e in range(len(Ecls))}
    while left:
        x0 = min(left); ox = {x0}; fr = [x0]
        while fr:
            u, e = fr.pop()
            for M, g in stab:
                y = (Lapp(g, lines[u]), EA[M][e])
                if y not in ox: ox.add(y); fr.append(y)
        left -= ox; res2.append((ph, x0[0], x0[1]))
    print(' phi orbit (size', len(orb), ') stabiliser', len(stab), ' possible U', Us, ' cumulative (G,N)', pairs2, ' (G,N,E)', len(res2)); sys.stdout.flush()
print('number of phi', len(phis2), ' covered by the orbits', len(seenphi))
print('Z5^2: (G,N) classes', pairs2, ' (G,N,E) classes', len(res2))
print('total (G,N)', len(pair25) + pairs2, ' (G,N,E)', len(res25) + len(res2))
json.dump({'Z25': [[list(t[0]), t[2]] for t in res25], 'Z52': [[[list(t[0][0]), list(t[0][1])], t[1], t[2]] for t in res2],
           'Ecls': Ecls, 'lines': [sorted(L) for L in lines]}, open('cases.json', 'w'))
