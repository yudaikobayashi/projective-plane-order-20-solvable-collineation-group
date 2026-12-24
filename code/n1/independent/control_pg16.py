# 独立の対照: PG(2,16) で H = <tau>, tau(X:Y:Z) = (X^4 + aZ^4 : Y^4 + bZ^4 : Z^4), a, b は F4 の外。
# tau^2 は平行移動 (elation)、H は l_inf の外で半正則。N1 の証明で使う数え上げ
#  (a) H 固定点 R を通る直線の H-軌道のうち点軌道 X と交わるのは 1 個だけ、しかも 1 点ずつ
#  (b) X != X': |X'| - |cx ∩ X'| = s + sum p p'   ;  X = X': |X| - |cx ∩ X| = sum p(p-1)
#      (s = 固定点 R で X, X' が同じ直線軌道に乗る個数、p = 非固定点を通る直線軌道との交わり数)
# を全対・全点で確かめる。元の担当のプログラムは見ていない。
import itertools, sys

# F16 = F2[w]/(w^4+w+1)
def gmul(x, y):
    r = 0
    while y:
        if y & 1: r ^= x
        y >>= 1; x <<= 1
        if x & 16: x ^= 0b10011
    return r
def gpow(x, e):
    r = 1
    for _ in range(e): r = gmul(r, x)
    return r
INV = [0] + [next(y for y in range(1, 16) if gmul(x, y) == 1) for x in range(1, 16)]
F4 = {x for x in range(16) if gpow(x, 4) == x}
assert len(F4) == 4

def norm(v):
    for c in v:
        if c:
            i = INV[c]; return tuple(gmul(i, t) for t in v)
pts = sorted({norm(v) for v in itertools.product(range(16), repeat=3) if any(v)})
assert len(pts) == 273
pidx = {p: i for i, p in enumerate(pts)}
lines = pts  # 直線 [u] : u.x = 0
def inc(p, u):
    s = 0
    for a, b in zip(p, u): s ^= gmul(a, b)
    return s == 0
L = [frozenset(i for i, p in enumerate(pts) if inc(p, u)) for u in lines]
assert all(len(l) == 17 for l in L)
lidx = {l: j for j, l in enumerate(L)}

def make_tau(a, b):
    def f(p):
        X, Y, Z = p
        return norm((gpow(X, 4) ^ gmul(a, gpow(Z, 4)), gpow(Y, 4) ^ gmul(b, gpow(Z, 4)), gpow(Z, 4)))
    return [pidx[f(p)] for p in pts]

def run(a, b):
    tp = make_tau(a, b)
    tl = [lidx[frozenset(tp[i] for i in l)] for l in L]
    linf = lidx[frozenset(i for i, p in enumerate(pts) if p[2] == 0)]
    assert tl[linf] == linf
    # 群 H = <tau> の元(点・直線の置換)
    Hp = [list(range(273))]; Hl = [list(range(273))]
    while True:
        np_ = [tp[i] for i in Hp[-1]]; nl = [tl[j] for j in Hl[-1]]
        if np_ == Hp[0]: break
        Hp.append(np_); Hl.append(nl)
    h = len(Hp)
    off = [i for i in range(273) if i not in L[linf]]
    # 半正則の確認
    for g in range(1, h):
        assert all(Hp[g][i] != i for i in off), "not semiregular"
    # tau^2 が elation: 中心 c
    t = Hp[2] if h == 4 else None
    fixl_t = [j for j in range(273) if Hl[2][j] == j]
    cset = set.intersection(*[set(L[j]) for j in fixl_t])
    assert len(cset) == 1; c = cset.pop(); assert c in L[linf]
    assert all(Hp[2][i] == i for i in L[linf]) and all(Hp[2][i] != i for i in off)
    def orb(i, G): return frozenset(G[g][i] for g in range(h))
    porb = sorted({orb(i, Hp) for i in off}, key=min)
    lnotc = [j for j in range(273) if c not in L[j]]
    lorb = sorted({orb(j, Hl) for j in lnotc}, key=min)
    assert all(len(o) == h for o in porb) and all(len(o) == h for o in lorb)
    onl = L[linf]
    Rfix = [r for r in onl if r != c and all(Hp[g][r] == r for g in range(h))]
    Qnon = [q for q in onl if q != c and q not in Rfix]
    def line_through(x, y): return next(j for j in range(273) if x in L[j] and y in L[j])
    lorb_of = {}
    for k, o in enumerate(lorb):
        for j in o: lorb_of[j] = k
    # (a)
    for X in porb:
        for R in Rfix:
            hit = {}
            for k, o in enumerate(lorb):
                if any(R in L[j] for j in o):
                    cnt = [len(L[j] & X) for j in o]
                    if any(cnt): hit[k] = cnt
            assert len(hit) == 1 and all(v == 1 for v in list(hit.values())[0]), "(a) fails"
    # p 行列(非固定点を通る直線の軌道)
    Qorbs = [k for k, o in enumerate(lorb) if any(q in L[next(iter(o))] for q in Qnon)]
    def p(X, k): return len(L[next(iter(lorb[k]))] & X)
    def cls(X, R):
        x = next(iter(X)); return lorb_of[line_through(x, R)]
    nchk = 0
    for X in porb:
        for x in X:
            cx = line_through(x, c)
            # 直線 L̄ のうち x を通る本数 = p(X, L̄)
            for k in Qorbs:
                assert sum(1 for j in lorb[k] if x in L[j]) == p(X, k)
            for Y in porb:
                lhs = len(Y) - len(L[cx] & Y)
                if X == Y:
                    rhs = sum(p(X, k) * (p(X, k) - 1) for k in Qorbs)
                else:
                    s = sum(1 for R in Rfix if cls(X, R) == cls(Y, R))
                    rhs = s + sum(p(X, k) * p(Y, k) for k in Qorbs)
                assert lhs == rhs, (lhs, rhs)
                nchk += 1
    fixc = [j for j in range(273) if c in L[j] and j != linf and tl[j] == j]
    return dict(order=h, porb=len(porb), lorb=len(lorb), Rfix=len(Rfix), Qnon=len(Qnon),
                fixed_c_lines=len(fixc), checks=nchk)

done = 0
for a in range(16):
    if a in F4: continue
    for b in (0, a, next(x for x in range(16) if x not in F4 and x != a)):
        res = run(a, b)
        print("a=%d b=%d" % (a, b), res, "OK"); done += 1
        if done >= 4: sys.exit(0)
