# 陽性対照の生成(独立再計算 indep50)。PG(2,q)(q = 4, 8, 16)の上三角ユニポテント群の中から、
# 旗 (c,l) を固定し、l の外の点と c を通らない直線に半正則な可換部分群 H で、
# c-直線の固定群 W と l の点の固定群 W'_b の位数がどれも q/2 のもの(行も列も 2 軌道)を探し、
# 実在の配列 D_(ε,j)(行 1,2 は m_0 の上、行 3 は別の c-直線軌道の点)を書き出す。
# 使い方: python ctrl_gen.py q |H| 最大個数 乱数種
import sys, os, random, itertools
D = os.path.dirname(os.path.abspath(__file__))
q = int(sys.argv[1]); HO = int(sys.argv[2]); MAXN = int(sys.argv[3]); seed = int(sys.argv[4])
random.seed(seed)
poly = {4: 0b111, 8: 0b1011, 16: 0b10011}[q]
deg = q.bit_length() - 1
def gm(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a >> deg & 1: a ^= poly
    return r
def ginv(a): return next(b for b in range(1, q) if gm(a, b) == 1)
def norm(v):
    for t in v:
        if t:
            i = ginv(t); return tuple(gm(i, s) for s in v)
pts = sorted({norm((x, y, z)) for x in range(q) for y in range(q) for z in range(q) if (x, y, z) != (0, 0, 0)})
pidx = {p: i for i, p in enumerate(pts)}
lines = pts[:]  # [u:v:w]
def inc(p, L): return (gm(L[0], p[0]) ^ gm(L[1], p[1]) ^ gm(L[2], p[2])) == 0
lpts = [frozenset(i for i, p in enumerate(pts) if inc(p, L)) for L in lines]
lidx = {s: i for i, s in enumerate(lpts)}
c = pidx[(1, 0, 0)]; l = lidx[frozenset(i for i, p in enumerate(pts) if p[2] == 0)]
assert c in lpts[l]
def apply(M, p):
    return norm(tuple(gm(M[r][0], p[0]) ^ gm(M[r][1], p[1]) ^ gm(M[r][2], p[2]) for r in range(3)))
def perm_of(M):
    pp = tuple(pidx[apply(M, p)] for p in pts)
    lp = tuple(lidx[frozenset(pp[i] for i in s)] for s in lpts)
    return pp, lp
els = []
for a in range(q):
    for b in range(q):
        for d in range(q):
            M = ((1, a, b), (0, 1, d), (0, 0, 1))
            els.append(perm_of(M))
ident = els[0]
assert ident[0] == tuple(range(len(pts)))
off = [i for i in range(len(pts)) if i not in lpts[l]]
notc = [j for j in range(len(lines)) if c not in lpts[j]]
def good(g):
    return all(g[0][i] != i for i in off) and all(g[1][j] != j for j in notc)
E = [g for g in els if g != ident and good(g)]
def comp(g, h):  # g∘h
    return tuple(g[0][i] for i in h[0]), tuple(g[1][j] for j in h[1])
def comm(g, h): return comp(g, h) == comp(h, g)
def closure(gens):
    S = {ident}
    fr = [ident]
    while fr:
        nf = []
        for s in fr:
            for g in gens:
                t = comp(s, g)
                if t not in S: S.add(t); nf.append(t)
        fr = nf
    return frozenset(S)

def automs(tab, W):
    # 抽象群の自己同型(生成元の像を全部試す)で W を保つもの
    N = len(tab)
    def gen_by(gs):
        S = {0}
        while True:
            T = S | {tab[a][g] for a in S for g in gs}
            if T == S: return S
            S = T
    gens = []
    while len(gen_by(gens)) < N:
        gens.append(next(x for x in range(N) if x not in gen_by(gens)))
    def order(x):
        k, y = 1, x
        while y != 0: y = tab[y][x]; k += 1
        return k
    res = []
    for imgs in itertools.product(*[[y for y in range(N) if order(y) == order(g)] for g in gens]):
        f = {0: 0}; fr = [0]; ok = True
        while fr and ok:
            nf = []
            for a in fr:
                for g, ig in zip(gens, imgs):
                    b = tab[a][g]; ib = tab[f[a]][ig]
                    if b in f:
                        if f[b] != ib: ok = False; break
                    else: f[b] = ib; nf.append(b)
                if not ok: break
            fr = nf
        if not ok or len(set(f.values())) != N: continue
        if all(f[tab[a][b]] == tab[f[a]][f[b]] for a in range(N) for b in range(N)) and sorted(f[w] for w in W) == sorted(W):
            res.append([f[x] for x in range(N)])
    return res
Eset = set(E) | {ident}
# 可換部分群を位数を上げながら作る
subs = {frozenset([ident])}
found = set()
for _ in range(10):
    new = set()
    for S in subs:
        for g in E:
            if g in S: continue
            if not all(comm(g, s) for s in S): continue
            T = closure(list(S) + [g])
            if len(T) > HO or not T <= Eset: continue
            new.add(T)
    subs = new
    for S in subs:
        if len(S) == HO: found.add(S)
    subs = {S for S in subs if len(S) < HO}
    if not subs: break
print('abelian semiregular subgroups of order', HO, ':', len(found))
clines = [j for j in range(len(lines)) if c in lpts[j] and j != l]
lptsx = [i for i in lpts[l] if i != c]
n = q
out = []
FL = sorted(found, key=lambda s: sorted(s)); random.shuffle(FL)
stats = {}
for S in FL:
    H = [ident] + sorted(x for x in S if x != ident)
    hi = {h: i for i, h in enumerate(H)}
    stab_l = lambda j: [i for i, h in enumerate(H) if h[1][j] == j]
    stab_p = lambda p: [i for i, h in enumerate(H) if h[0][p] == p]
    if any(len(stab_l(j)) != n // 2 for j in clines): continue
    if any(len(stab_p(p)) != n // 2 for p in lptsx): continue
    # 軌道
    def orbits(objs, act):
        seen = set(); res = []
        for o in objs:
            if o in seen: continue
            orb = {act(h, o) for h in H}; seen |= orb; res.append(sorted(orb))
        return res
    corb = orbits(clines, lambda h, j: h[1][j])
    porb = orbits(lptsx, lambda h, p: h[0][p])
    if len(corb) < 2: continue
    nW = len({tuple(stab_l(o[0])) for o in corb}); nWp = len({tuple(stab_p(o[0])) for o in porb} | {tuple(stab_l(o[0])) for o in corb})
    stats[(nW, nWp)] = stats.get((nW, nWp), 0) + 1
    Zs = set(range(len(H)))
    for j in clines: Zs &= set(stab_l(j))
    tab = [[hi[comp(H[a], H[b])] for b in range(len(H))] for a in range(len(H))]
    for oi in range(len(corb)):
        m0 = random.choice(corb[oi])
        W = stab_l(m0)
        onm = [p for p in lpts[m0] if p != c]
        worb = orbits(onm, lambda h, p: h[0][p])
        worb = [o for o in worb]
        if len(worb) != 2: continue
        # W-軌道は W で、h ∈ H 全体ではない: m0 上の点を W で分ける
        wo = []; seen = set()
        for p in onm:
            if p in seen: continue
            o = {H[w][0][p] for w in W}; seen |= o; wo.append(sorted(o))
        assert len(wo) == 2
        x1 = random.choice(wo[0]); x2 = random.choice(wo[1])
        if random.random() < 0.5: x1, x2 = x2, x1
        oj = random.choice([k for k in range(len(corb)) if k != oi])
        m3 = random.choice(corb[oj]); x3 = random.choice([p for p in lpts[m3] if p != c])
        W3 = stab_l(m3)
        cols = []; Wps = []
        for po in porb:
            R = random.choice(po); Wp = stab_p(R)
            thr = [j for j in range(len(lines)) if R in lpts[j] and j != l]
            lo = []; seen = set()
            for j in thr:
                if j in seen: continue
                o = {H[w][1][j] for w in Wp}; seen |= o; lo.append(sorted(o))
            assert len(lo) == 2
            L1 = random.choice(lo[0]); L2 = random.choice(lo[1])
            if random.random() < 0.5: L1, L2 = L2, L1
            cols += [L1, L2]; Wps.append(Wp)
        def row(x):
            return [sum(1 << i for i, h in enumerate(H) if h[0][x] in lpts[L]) for L in cols]
        rows = [row(x1), row(x2), row(x3)]
        name = f'ctrl_q{q}_h{HO}_{len(out)}'
        with open(os.path.join(D, 'cfg', name + '.cfg'), 'w') as f:
            f.write(f'order {len(H)}\nn {n}\ntable\n')
            for r in tab: f.write(' '.join(map(str, r)) + '\n')
            f.write('W ' + ' '.join(map(str, [len(W)] + W)) + '\n')
            Zl = sorted(Zs); f.write('Z ' + ' '.join(map(str, [len(Zl)] + Zl)) + '\n')
            f.write(f'blocks {len(Wps)}\n')
            for s in Wps: f.write('Wp ' + ' '.join(map(str, [len(s)] + s)) + '\n')
            f.write('w3count 1\nW3 ' + ' '.join(map(str, [len(W3)] + W3)) + '\n')
            auts = automs(tab, W)
            f.write(f'auts {len(auts)}\n')
            for au in auts: f.write('aut ' + ' '.join(map(str, au)) + '\n')
            f.write('end\n')
        with open(os.path.join(D, 'cfg', name + '.real'), 'w') as f:
            for r in rows: f.write(' '.join(format(x, 'x') for x in r) + '\n')
        vblk = sum(1 for s in Wps if sorted(s) != sorted(W))
        out.append((name, len(corb), len(porb), vblk, len(Zs), nW))
        if len(out) >= MAXN: break
for o in out: print(o)
print('stats (distinct W among c-line orbits, distinct among all W and Wp):', stats)
