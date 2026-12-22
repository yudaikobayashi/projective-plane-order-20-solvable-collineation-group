# Generate the groups of order 100 with Sylow 2-subgroup Z4 (P = Z25 or Z5^2, H = P x| <s>),
# their subgroups W of order 10 containing all involutions, and W classes under Aut(H).
# Output: cases/<name>_w<k>.txt (lower case)  (format: N n_plane ; N lines of mult table ; line with W elements)
# Independent recheck, 2026-12-23. Element index = k*25 + p, p in P encoded 0..24.
import itertools, os, sys, ctypes
if os.name == 'nt':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)  # IDLE

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "cases")
os.makedirs(OUT, exist_ok=True)

def make_P(kind):
    if kind == "Z25":
        add = lambda x, y: (x + y) % 25
        neg = lambda x: (-x) % 25
    else:
        def add(x, y):
            return ((x % 5 + y % 5) % 5) + 5 * (((x // 5) + (y // 5)) % 5)
        def neg(x):
            return ((-(x % 5)) % 5) + 5 * ((-(x // 5)) % 5)
    return add, neg

def act_table(kind, A):
    # returns list act[p] = A(p)
    if kind == "Z25":
        return [(A * p) % 25 for p in range(25)]
    (a, b), (c, d) = A
    t = []
    for p in range(25):
        x, y = p % 5, p // 5
        x2, y2 = (a * x + b * y) % 5, (c * x + d * y) % 5
        t.append(x2 + 5 * y2)
    return t

def build(kind, A):
    add, neg = make_P(kind)
    act = act_table(kind, A)
    actk = [list(range(25))]
    for k in range(1, 4):
        actk.append([act[q] for q in actk[-1]])
    assert [act[q] for q in actk[3]] == list(range(25)), "A^4 != 1"
    N = 100
    mul = [[0] * N for _ in range(N)]
    for i in range(N):
        k1, p1 = divmod(i, 25)
        for j in range(N):
            k2, p2 = divmod(j, 25)
            mul[i][j] = ((k1 + k2) % 4) * 25 + add(p1, actk[k1][p2])
    return mul

def check_group(mul):
    N = len(mul)
    for a in range(N):
        for b in range(N):
            ab = mul[a][b]
            for c in range(0, N, 7):
                assert mul[ab][c] == mul[a][mul[b][c]]
    assert all(mul[0][x] == x and mul[x][0] == x for x in range(N))

def order(mul, x):
    k, y = 1, x
    while y != 0:
        y = mul[y][x]; k += 1
    return k

def gen_sub(mul, gens):
    S = {0}
    frontier = [0]
    while frontier:
        nf = []
        for x in frontier:
            for g in gens:
                y = mul[x][g]
                if y not in S:
                    S.add(y); nf.append(y)
        frontier = nf
    return frozenset(S)

def automorphisms(mul, kind):
    # P = elements with k=0 (indices 0..24) is characteristic (normal Sylow 5).
    N = len(mul)
    s = 25  # (k=1, p=0)
    if kind == "Z25":
        Pgens = [1]
    else:
        Pgens = [1, 5]
    ords = [order(mul, x) for x in range(N)]
    gens = Pgens + [s]
    auts = []
    cand_P = [x for x in range(25)]
    for imgs in itertools.product(*([cand_P] * len(Pgens) + [[x for x in range(N) if ords[x] == 4]])):
        if any(ords[imgs[i]] != ords[gens[i]] for i in range(len(gens))):
            continue
        # extend by BFS on words
        phi = {0: 0}
        frontier = [0]
        ok = True
        while frontier and ok:
            nf = []
            for x in frontier:
                for g, ig in zip(gens, imgs):
                    y = mul[x][g]; iy = mul[phi[x]][ig]
                    if y in phi:
                        if phi[y] != iy:
                            ok = False; break
                    else:
                        phi[y] = iy; nf.append(y)
                if not ok:
                    break
            frontier = nf
        if not ok or len(phi) != N or len(set(phi.values())) != N:
            continue
        # full hom check
        good = all(phi[mul[a][b]] == mul[phi[a]][phi[b]] for a in range(N) for b in range(0, N, 3))
        if good:
            auts.append([phi[x] for x in range(N)])
    return auts

GROUPS = [
    ("Z100", "Z25", 1),
    ("Dic25", "Z25", 24),
    ("Z25sZ4faithful", "Z25", 7),
    ("Z5xZ20", "Z5sq", ((1, 0), (0, 1))),
    ("Z5sqsZ4_minusI", "Z5sq", ((4, 0), (0, 4))),
    ("Z5xDic5", "Z5sq", ((1, 0), (0, 4))),
    ("Z5xF20", "Z5sq", ((1, 0), (0, 2))),
    ("Z5sqsZ4_diag_m1_2", "Z5sq", ((4, 0), (0, 2))),
    ("Z5sqsZ4_diag_2_2", "Z5sq", ((2, 0), (0, 2))),
    ("Z5sqsZ4_diag_2_3", "Z5sq", ((2, 0), (0, 3))),
]

def main():
    summary = []
    for name, kind, A in GROUPS:
        mul = build(kind, A)
        check_group(mul)
        N = 100
        ords = [order(mul, x) for x in range(N)]
        invols = [x for x in range(N) if ords[x] == 2]
        centre_z = [x for x in invols if all(mul[x][y] == mul[y][x] for y in range(N))]
        # subgroups of order 10
        subs = set()
        for v in range(N):
            if ords[v] != 5: continue
            for t in invols:
                S = gen_sub(mul, [v, t])
                if len(S) == 10:
                    subs.add(S)
        Ws = [S for S in subs if all(t in S for t in invols)]
        auts = automorphisms(mul, kind)
        # classes of W under Aut
        Ws_sorted = sorted(Ws, key=lambda S: sorted(S))
        cls = []
        seen = set()
        for S in Ws_sorted:
            if S in seen: continue
            orb = set()
            for f in auts:
                orb.add(frozenset(f[x] for x in S))
            seen |= orb
            cls.append((S, len(orb)))
        line = f"{name}: |Aut|={len(auts)}, involutions={len(invols)}, central involution={'yes' if centre_z else 'no'}, " \
               f"subgroups of order 10={len(subs)}, containing all involutions={len(Ws)}, Aut-classes={len(cls)}"
        # isomorphism type of each W: cyclic or dihedral
        for k, (S, osz) in enumerate(cls):
            cyc = any(ords[x] == 10 for x in S)
            stab = sum(1 for f in auts if frozenset(f[x] for x in S) == S)
            line += f"\n   W{k}: {'Z10' if cyc else 'D10'}, orbit size {osz}, |Aut_W|={stab}, elements {sorted(S)}"
            with open(os.path.join(OUT, f"{name}_W{k}.txt".lower()), "w") as fo:
                fo.write(f"{N} 20\n")
                for i in range(N):
                    fo.write(" ".join(map(str, mul[i])) + "\n")
                fo.write(" ".join(map(str, sorted(S))) + "\n")
        print(line)
        summary.append(line)

    with open(os.path.join(OUT, "groups_summary.txt"), "w") as fo:
        fo.write("\n".join(summary) + "\n")


if __name__ == '__main__':
    main()
