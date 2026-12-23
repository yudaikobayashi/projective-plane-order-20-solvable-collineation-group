# ctrl_ii.py -- explicit check of the dual transversal property (ii) on real planes.
# (a) PG(2,8), PG(2,16) at the Hbar-level (ctrl.build): T_(i,(b,1)) + T_(i,(b,2)) is a transversal of Wbar; T_((a,1),j) + T_((a,2),j) too.
# (b) a V-block-like situation: PG(2,q), H = full group of translations-free? see below (general statement: for a point R of l
#     with stabiliser H_R, and representatives L_1..L_k of the H_R-orbits of lines != l through R, the sets
#     D_beta = {h : h x in L_beta} form together a transversal of H_R in H, provided H is semiregular on these lines).
from ctrl import *
import itertools
def a_check(name, m, poly, gens, Z0, U, zel):
    G, T, same, n, u = build(m, poly, gens, Z0, U, zel, verbose=False)
    R, C = len(T), len(T[0])
    Q = G.N // 2
    okc = all(len(T[i][2*b]) + len(T[i][2*b+1]) == Q and len({G.rep[s] for s in T[i][2*b] | T[i][2*b+1]}) == Q for i in range(R) for b in range(C // 2))
    okr = all(len(T[2*a][j]) + len(T[2*a+1][j]) == Q and len({G.rep[s] for s in T[2*a][j] | T[2*a+1][j]}) == Q for a in range(R // 2) for j in range(C))
    print(name, "column pairs (ii):", okc, " row pairs (i):", okr); return okc and okr
res = []
res.append(a_check("PG(2,8) Z4", 3, 0b1011, [(1, 2)], [0, 1, 2, 3], [0, 1], 2))
res.append(a_check("PG(2,8) Z2^2", 3, 0b1011, [(1, 2)], [0, 1, 2, 3], [0, 2], 1))
q, fm = gf(4, 0b10011)
for lam, a1, a2 in [(1, 1, 2), (2, 1, 2), (3, 2, 5)]:
    sq = {fm(lam, fm(a, a)) for a in (a1, a2, a1 ^ a2)}; Z0 = set({0} | sq)
    for b in range(1, 16):
        if len(Z0) >= 8: break
        if b not in Z0: Z0 |= {x ^ b for x in Z0}
    Z0 = sorted(Z0)
    for x, y in list(itertools.combinations([b for b in Z0 if b], 2))[:3]:
        Us = sorted({0, x, y, x ^ y}); zel = [b for b in Z0 if b not in Us][0]
        res.append(a_check("PG(2,16) lam=%d U=%s" % (lam, Us), 4, 0b10011, [(a1, fm(lam, a1)), (a2, fm(lam, a2))], Z0, Us, zel))
# (b) stabilisers W != W': PG(2,q) q = 4, 8; H = <M(a,b,d)> any subgroup of the unitriangular group that is semiregular on
# the affine points and on the lines not through c.  Take H = <g> Z0 as above (W = W' = Z0), and compare with a subgroup
# where the stabiliser of R is smaller than that of m: not available in PG(2,q) for p-groups (see LOG), so (b) is tested
# in the general form with H_R only: PG(2,8), H = <g, Z> of order 16, all points R.
def b_check(m, poly, a, d):
    q, fm = gf(m, poly)
    def hm(x, y): return (x[0] ^ y[0], x[1] ^ y[1] ^ fm(x[0], y[2]), x[2] ^ y[2])
    H = {(0, 0, 0)}; fr = [(0, 0, 0)]; gens = [(a, 0, d)] + [(0, b, 0) for b in range(q)]
    while fr:
        nw = []
        for h in fr:
            for g in gens:
                x = hm(h, g)
                if x not in H: H.add(x); nw.append(x)
        fr = nw
    H = sorted(H)
    def actp(h, p): return (p[0] ^ fm(h[0], p[1]) ^ h[1], p[1] ^ h[2])
    def actl(h, L): return (L[0] ^ h[0], fm(L[0] ^ h[0], h[2]) ^ L[1] ^ h[1])
    def inc(p, L): return p[0] == (fm(L[0], p[1]) ^ L[1])
    ok = True
    for be in range(q):
        HR = [h for h in H if actl(h, (be, 0))[0] == be]
        reps = []; seen = set()
        for ga in range(q):
            if (be, ga) in seen: continue
            seen |= {actl(h, (be, ga)) for h in HR}; reps.append((be, ga))
        for p in [(0, 0), (3 % q, 1), (5 % q, 6 % q)]:
            D = [h for h in H for L in reps if inc(actp(h, p), L)]
            # transversal of H_R in H: the cosets h*H_R (abelian here)
            cos = {frozenset(hm(h, w) for w in HR) for h in D}
            ok &= (len(D) == len(H) // len(HR) == len(cos))
    print("general (ii), PG(2,%d), |H| = %d:" % (q, len(H)), ok); return ok
res.append(b_check(3, 0b1011, 1, 2)); res.append(b_check(2, 0b111, 1, 2)); res.append(b_check(4, 0b10011, 3, 7))
print("ALL OK:", all(res))
