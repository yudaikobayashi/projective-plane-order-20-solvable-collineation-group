# 陽性対照(自作): 実在の平面 PG(2,q) で、模型 E25 と同じ形(4×4 ブロック、S4 値、ブロックの長さ h、λ = h)の配列を作る。
#   q = 8 : g = J3(位数 4)、U = <g^2>(位数 2 の elation)、h = 2
#   q = 16: g(v) = M v^σ(σ = x ↦ x^4、M = 上三角単位行列 [[1,a,b],[0,1,c],[0,0,1]]、a, c ∉ GF(4))、g は位数 8、
#           g^4 = I + t0 E13(t0 ∈ GF(4)^*)、U = {I + t E13 : t ∈ GF(4)}(位数 4 の (c,l)-elation 群、g が正規化)、h = 4
# 出力: 配列(行ごとに 4 ブロック × h 個の S4 番号、Rust 側と同じ辞書順の番号)と、条件 (E) の検査。
import sys, random, itertools

def make_field(m, poly):
    q = 1 << m
    def mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            b >>= 1
            a <<= 1
            if a & q: a ^= poly
        return r
    M = [[mul(a, b) for b in range(q)] for a in range(q)]
    inv = [0] * q
    for a in range(1, q):
        for b in range(1, q):
            if M[a][b] == 1: inv[a] = b
    return q, M, inv

def build(qq, seed):
    if qq == 8:
        q, MUL, INV = make_field(3, 0b1011); spow = 1
        Mat = [[1, 1, 0], [0, 1, 1], [0, 0, 1]]
    else:
        q, MUL, INV = make_field(4, 0b10011); spow = 4
        gf4 = [x for x in range(q) if pw(MUL, x, 4) == x]
        assert len(gf4) == 4
        a = next(x for x in range(q) if x not in gf4)
        c = next(x for x in range(q) if x not in gf4 and x != a)
        b = 7
        Mat = [[1, a, b], [0, 1, c], [0, 0, 1]]
    def norm(v):
        for t in v:
            if t:
                it = INV[t]; return tuple(MUL[it][x] for x in v)
        raise ValueError
    pts = sorted({norm(v) for v in itertools.product(range(q), repeat=3) if any(v)})
    pid = {p: i for i, p in enumerate(pts)}
    def dot(L, P):
        s = 0
        for x, y in zip(L, P): s ^= MUL[x][y]
        return s
    lines = [frozenset(pid[P] for P in pts if dot(L, P) == 0) for L in pts]
    lid = {L: i for i, L in enumerate(lines)}
    def frob(v): return tuple(pw(MUL, x, spow) for x in v)
    def apply(Mt, v):
        out = []
        for r in range(3):
            s = 0
            for k in range(3): s ^= MUL[Mt[r][k]][v[k]]
            out.append(s)
        return tuple(out)
    gp = [pid[norm(apply(Mat, frob(P)))] for P in pts]
    def lmap(perm): return [lid[frozenset(perm[x] for x in L)] for L in lines]
    gl = lmap(gp)
    def comp(p1, p2): return [p1[p2[x]] for x in range(len(p2))]
    # 位数と U
    order = 1; cur = gp[:]
    while cur != list(range(len(pts))): cur = comp(gp, cur); order += 1
    c = pid[(1, 0, 0)]
    l = lid[frozenset(pid[P] for P in pts if P[2] == 0)]
    if qq == 8:
        h = 2
        Ugens = [comp(gp, gp)]
    else:
        h = 4
        gf4 = [x for x in range(q) if pw(MUL, x, 4) == x]
        Ugens = []
        for t in gf4:
            if t:
                E = [[1, 0, t], [0, 1, 0], [0, 0, 1]]
                Ugens.append([pid[norm(apply(E, P))] for P in pts])
    # U の元を全部
    ident = list(range(len(pts)))
    U = {tuple(ident)}
    frontier = [ident]
    while frontier:
        x = frontier.pop()
        for y in Ugens:
            z = tuple(comp(y, list(x)))
            if z not in U: U.add(z); frontier.append(list(z))
    U = [list(u) for u in U]
    Ul = [lmap(u) for u in U]
    gh = ident
    for _ in range(h): gh = comp(gp, gh)
    assert tuple(gh) in {tuple(u) for u in U}, "g^h not in U"
    # U は (c,l)-elation: l を点ごとに固定、c を通る直線を固定
    for u in U:
        assert all(u[x] == x for x in lines[l])
    assert gp[c] == c and gl[l] == l
    n = qq
    clines = [L for L in range(len(lines)) if c in lines[L] and L != l]
    lpts = [x for x in lines[l] if x != c]
    rng = random.Random(seed)
    def orbit_reps(items, act):
        seen = set(); reps = []
        for x in items:
            if x in seen: continue
            reps.append(x)
            y = x
            for _ in range(h):
                assert y not in seen or y == x
                seen.add(y); y = act[y]
            assert y == x
        return reps
    mreps = orbit_reps(clines, gl); rreps = orbit_reps(lpts, gp)
    rng.shuffle(mreps); rng.shuffle(rreps)
    assert len(mreps) == 4 and len(rreps) == 4
    # 点類(l の外の U-軌道)と直線類(c を通らない直線の U-軌道)
    def pclass(x): return frozenset(u[x] for u in U)
    def lclass(L): return frozenset(ul[L] for ul in Ul)
    def gpow_p(x, k):
        for _ in range(k): x = gp[x]
        return x
    def gpow_set(S, k, act):
        for _ in range(k): S = frozenset(act[x] for x in S)
        return S
    arr = []
    perms = list(itertools.permutations(range(4)))
    # 直線類の番号は列ブロック b ごとに 1 回だけ決める(全行で共通)
    LCS = []
    for b in range(4):
        R = rreps[b]
        lcs = sorted({lclass(L) for L in range(len(lines)) if R in lines[L] and L != l}, key=min)
        assert len(lcs) == 4
        rng.shuffle(lcs)
        LCS.append(lcs)
    for a in range(4):
        m = mreps[a]
        pcs = sorted({pclass(x) for x in lines[m] if x != c}, key=min)
        assert len(pcs) == 4
        rng.shuffle(pcs)
        row = []
        for b in range(4):
            R = rreps[b]
            lcs = LCS[b]
            blk = []
            for k in range(h):
                Rk = gpow_p(R, k)
                lk = [gpow_set(Lc, k, gl) for Lc in lcs]   # g^k L_{b,j}
                s = []
                for i in range(4):
                    x = min(pcs[i])
                    L = next(L for L in range(len(lines)) if x in lines[L] and Rk in lines[L])
                    j = [jj for jj in range(4) if L in lk[jj]]
                    assert len(j) == 1
                    s.append(j[0])
                blk.append(perms.index(tuple(s)))
            row.append(blk)
        arr.append(row)
    return arr, h, order

def pw(MUL, x, e):
    r = 1
    for _ in range(e): r = MUL[r][x]
    return r

def funcs(arr, h):
    perms = list(itertools.permutations(range(4)))
    out = []
    for a, row in enumerate(arr):
        for u in range(h):
            for i in range(4):
                out.append(((a, u), tuple(perms[row[b][(k - u) % h]][i] for b in range(4) for k in range(h))))
    return out

def check(arr, h):
    fs = funcs(arr, h)
    bad = 0
    for x in range(len(fs)):
        for y in range(x + 1, len(fs)):
            ag = sum(1 for p, r in zip(fs[x][1], fs[y][1]) if p == r)
            want = 0 if fs[x][0] == fs[y][0] else h
            if ag != want: bad += 1
    return bad

if __name__ == "__main__":
    qq = int(sys.argv[1]); seed = int(sys.argv[2]); out = sys.argv[3]
    arr, h, order = build(qq, seed)
    bad = check(arr, h)
    # 1 か所変えたもの
    arr2 = [[blk[:] for blk in row] for row in arr]
    arr2[1][2][1] = (arr2[1][2][1] + 1) % 24
    bad2 = check(arr2, h)
    print(f"PG(2,{qq}) seed {seed}: |g| = {order}, h = {h}, violations {bad}, after 1 change {bad2}")
    with open(out, "w") as f:
        for t in range(1, 5):
            f.write(" ".join(str(x) for row in arr[:t] for blk in row for x in blk) + "\n")
