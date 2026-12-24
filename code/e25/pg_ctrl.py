# Positive controls: PG(2,8) and PG(2,16) with an elation group U and g (g^2 in U, g free on the lines through c).
# Builds the array s^a_b(k) of the model from the plane, checks the equations from the definition,
# and writes rows files for std1.exe ext (first t rows; the real row t+1 must be among the rows found).
import itertools, sys, random
def gf(m, poly):
    q = 1 << m
    def mul(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            a <<= 1
            if a & q: a ^= poly
            b >>= 1
        return r
    return q, mul
def build(m, poly, Uvals, seed):
    q, mul = gf(m, poly)
    inv = {a: next(b for b in range(1, q) if mul(a, b) == 1) for a in range(1, q)}
    def norm(v):
        for x in v:
            if x: iv = inv[x]; return tuple(mul(iv, y) for y in v)
    pts = sorted({norm(v) for v in itertools.product(range(q), repeat=3) if any(v)})
    pid = {p: i for i, p in enumerate(pts)}
    lines = pts   # line [a,b,c]: a x + b y + c z = 0
    inc = lambda p, l: (mul(p[0], l[0]) ^ mul(p[1], l[1]) ^ mul(p[2], l[2])) == 0
    onl = [[i for i, p in enumerate(pts) if inc(p, l)] for l in lines]
    lset = [frozenset(x) for x in onl]; lid = {s: i for i, s in enumerate(lset)}
    def act(Mx):
        pp = [pid[norm(tuple(mul(Mx[r][0], p[0]) ^ mul(Mx[r][1], p[1]) ^ mul(Mx[r][2], p[2]) for r in range(3)))] for p in pts]
        lp = [lid[frozenset(pp[x] for x in onl[j])] for j in range(len(lines))]
        return pp, lp
    g = act([[1, 1, 0], [0, 1, 1], [0, 0, 1]])
    U = [act([[1, 0, a], [0, 1, 0], [0, 0, 1]]) for a in Uvals]
    n = q; c = pid[(1, 0, 0)]; l = lid[frozenset(i for i, p in enumerate(pts) if p[2] == 0)]
    assert all(u[0][x] == x for u in U for x in onl[l]) and g[0][c] == c and g[1][l] == l
    g2 = [g[0][g[0][x]] for x in range(len(pts))]; assert any(u[0] == g2 for u in U)
    rnd = random.Random(seed)
    clines = [j for j in range(len(lines)) if c in lset[j] and j != l]
    lpts = [x for x in onl[l] if x != c]
    pclass = lambda x: frozenset(u[0][x] for u in U)
    lclass = lambda j: frozenset(u[1][j] for u in U)
    h = 2
    def orbreps(items, perm):
        seen = set(); reps = []
        for x in items:
            if x not in seen:
                o = [x]; y = perm[x]
                while y != x: o.append(y); y = perm[y]
                assert len(o) == h; seen.update(o); reps.append(x)
        return reps
    ms = orbreps(clines, g[1]); Rs = orbreps(lpts, g[0]); rnd.shuffle(ms); rnd.shuffle(Rs)
    B = len(ms); ncl = n // len(U); assert ncl == 4 and B * h == n
    def gk(perm, k, x):
        for _ in range(k % h): x = perm[x]
        return x
    rows = []
    LCL = {}
    for R in Rs:
        through = [j for j in range(len(lines)) if R in lset[j] and j != l]
        lcl = sorted({lclass(j) for j in through}, key=sorted); rnd.shuffle(lcl); assert len(lcl) == 4
        LCL[R] = lcl
    for m_ in ms:
        cls = sorted({pclass(x) for x in onl[m_] if x != c}, key=sorted); rnd.shuffle(cls); assert len(cls) == 4
        row = []
        for R in Rs:
            lcl = LCL[R]
            blk = []
            for k in range(h):
                perm = []
                for i in range(4):
                    x = next(iter(cls[i]))
                    js = [j for j in range(4) if any(x in lset[gk(g[1], k, L)] for L in lcl[j])]
                    assert len(js) == 1; perm.append(js[0])
                assert sorted(perm) == [0, 1, 2, 3]; blk.append(tuple(perm))
            row.append(blk)
        rows.append(row)
    return n, h, B, len(U), rows
def check(h, B, lam, rows):
    bad = 0
    for a in range(B):
        for a2 in range(B):
            for u in range(h):
                if a == a2 and u == 0: continue
                for i in range(4):
                    for i2 in range(4):
                        cnt = sum(1 for b in range(B) for k in range(h) if rows[a][b][k][i] == rows[a2][b][(k-u) % h][i2])
                        if cnt != lam: bad += 1
    return bad
S4 = list(itertools.permutations(range(4))); sid = {p: i for i, p in enumerate(S4)}
def line(rows, t):
    return " ".join([str(t)] + [str(sid[p]) for a in range(t) for blk in rows[a] for p in blk])
def normrow(row):   # s_b(0) = id by relabelling the line classes at R_b
    out = []
    for blk in row:
        iv = [0]*4
        for i, j in enumerate(blk[0]): iv[j] = i
        out.append([tuple(iv[p[i]] for i in range(4)) for p in blk])
    return out
if __name__ == "__main__":
    for name, m, poly, Uv in (("pg8", 3, 0b1011, [0, 1]), ("pg16", 4, 0b10011, [0, 1, 2, 3]), ("pg16b", 4, 0b10011, [0, 1, 4, 5])):
        for seed in (1, 2):
            n, h, B, lam, rows = build(m, poly, Uv, seed)
            bad = check(h, B, lam, rows)
            # negative: change one entry
            r2 = [[list(blk) for blk in row] for row in rows]; r2[0][0][0] = (r2[0][0][0][1], r2[0][0][0][0]) + r2[0][0][0][2:]
            bad2 = check(h, B, lam, r2)
            print(name, "seed", seed, "n", n, "h", h, "B", B, "lam", lam, "violations", bad, "| after changing one entry:", bad2)
            with open("ctrl_%s_s%d.rows" % (name, seed), "w") as f:
                for t in range(1, B): f.write(line(rows, t) + "\n")
            with open("ctrl_%s_s%d.full" % (name, seed), "w") as f:
                f.write(line(rows, B) + "\n")
            if B == 4:
                with open("ctrl_%s_s%d.row1norm" % (name, seed), "w") as f:
                    f.write(line([normrow(rows[0])], 1) + "\n")
