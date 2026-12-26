"""Controls for k3x5.exe at size 6, n = 20.
(B) planted lifts on real n = 20 N-matrices: random splitting x of b, explicit targets D_s = U_s U_s* (no row gauge);
    must be 'found'.  Negative: target D_0[0][0] + 1 (must not be 'found').
(C) production path (target 20 I, row gauge on): W = block-diagonal 2x2 blocks [[a, b], [-conj b, conj a]] with |a|^2+|b|^2 = 20
    over Z[w], then random row/column permutations, random column shifts c_j (x_ij(d) = W_ij [d = c_j - r_i]) and
    random unit phases; b = coefficient sums of a non-negative splitting.  Must be 'found'.  Negative: one unit of b moved.
usage: python -I mkcontrol20.py  -> control20_in.txt"""
import sys, os, re, random
HERE = os.path.dirname(os.path.abspath(__file__))
def mw(u): return (-u[1], u[0] - u[1])
def wp(u, k):
    for _ in range(k % 3): u = mw(u)
    return u
def add(u, v): return (u[0] + v[0], u[1] + v[1])
def neg(u): return (-u[0], -u[1])
def conj(u): return (u[0] - u[1], -u[1])
def hp(u, v): (a, b), (c, d) = u, v; return (a * c + b * d - a * d, b * c - a * d)
def Us(x, n): return [[[add(add(x[i][j][0], wp(x[i][j][1], s)), wp(x[i][j][2], 2 * s)) for j in range(n)] for i in range(n)] for s in range(3)]
def targets(U, n):
    out = []
    for s in range(3):
        for i in range(n):
            for k in range(n):
                t = (0, 0)
                for j in range(n): t = add(t, hp(U[s][i][j], U[s][k][j]))
                out += [t[0], t[1]]
    return out
def line(name, b, tg=None):
    n = len(b)
    s = f"{name} | " + " / ".join(" ".join(str(b[i][j][d]) for j in range(n) for d in range(3)) for i in range(n))
    return s + (" | " + " ".join(map(str, tg)) if tg is not None else "") + "\n"
def options(m): return sorted(set((c0 - c2, c1 - c2) for c0 in range(m + 1) for c1 in range(m + 1 - c0) for c2 in [m - c0 - c1]))
def split_min(u):
    """non-negative c with c0 + c1 w + c2 w^2 = u = (a, b) (a + b w), minimal sum"""
    a, b = u; best = None
    for c2 in range(0, 20):
        c0, c1 = a + c2, b + c2
        if c0 >= 0 and c1 >= 0: return c0 + c1 + c2
    raise ValueError
out = open(os.path.join(HERE, "control20_in.txt"), "w")
random.seed(20)
sols = [l for l in open(os.path.join(HERE, "z3sym20_1_0.log")) if l.startswith("SOLUTION")]
for rep in range(8):
    m = re.match(r"SOLUTION cand (\d+) a0 (\d+) kappa (\(.*\)) eta (\(.*\)) rows (.*)", sols[rep * 97 % len(sols)])
    rows = [list(map(int, r.split())) for r in m.group(5).split("/")]
    b = [[[rows[i][3 * j + d] for d in range(3)] for j in range(6)] for i in range(6)]
    x = [[[random.choice(options(b[i][j][d])) for d in range(3)] for j in range(6)] for i in range(6)]
    tg = targets(Us(x, 6), 6)
    out.write(line(f"B_pos_cand{m.group(1)}_{rep}", b, tg))
    tg2 = tg[:]; tg2[0] += 1
    out.write(line(f"B_neg_target_cand{m.group(1)}_{rep}", b, tg2))
blocks = [((4, 0), (2, 0)), ((3, 1), (4, 1)), ((2, 0), (4, 0)), ((4, 1), (3, 1))]   # norms 16+4, 7+13
for rep in range(8):
    W = [[(0, 0)] * 6 for _ in range(6)]
    for k in range(3):
        a, bb = random.choice(blocks)
        W[2 * k][2 * k], W[2 * k][2 * k + 1] = a, bb
        W[2 * k + 1][2 * k], W[2 * k + 1][2 * k + 1] = neg(conj(bb)), conj(a)
    pr = random.sample(range(6), 6); pc = random.sample(range(6), 6)
    W = [[wp(W[pr[i]][pc[j]], random.randrange(3) if False else 0) for j in range(6)] for i in range(6)]
    rph = [random.randrange(3) for _ in range(6)]; cph = [random.randrange(3) for _ in range(6)]
    W = [[wp(W[i][j], rph[i] + cph[j]) for j in range(6)] for i in range(6)]
    r = [random.randrange(3) for _ in range(6)]; c = [random.randrange(3) for _ in range(6)]
    x = [[[W[i][j] if d == (c[j] - r[i]) % 3 else (0, 0) for d in range(3)] for j in range(6)] for i in range(6)]
    U = Us(x, 6)
    assert targets(U, 6) == sum([[20 if (i == k and t == 0) else 0 for i in range(6) for k in range(6) for t in range(2)] for s in range(3)], [])
    b = [[[split_min(x[i][j][d]) for d in range(3)] for j in range(6)] for i in range(6)]
    out.write(line(f"C_pos_{rep}", b))
    while True:
        i, j = random.randrange(6), random.randrange(6); d1, d2 = random.sample(range(3), 2)
        if b[i][j][d1]: break
    b2 = [[cc[:] for cc in rr] for rr in b]; b2[i][j][d1] -= 1; b2[i][j][d2] += 1
    out.write(line(f"C_neg_move_{rep}", b2))
out.close(); print("written")
