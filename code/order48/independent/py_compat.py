# py_compat.py — independent (numpy, brute force over all long parts) count of rows compatible with a given rep.
# usage: python py_compat.py <rep index> ...   (n = 20 only). Own A4 / E_u implementation (not shared with rk48.rs).
import sys, itertools, numpy as np
def parity(p): return sum(1 for i in range(4) for j in range(i + 1, 4) if p[i] > p[j]) % 2
perms = [p for p in itertools.product(range(4), repeat=4) if len(set(p)) == 4 and parity(p) == 0]
pidx = {p: i for i, p in enumerate(perms)}
mul = [[pidx[tuple(perms[a][perms[b][x]] for x in range(4))] for b in range(12)] for a in range(12)]
inv = [next(b for b in range(12) if mul[a][b] == 0) for a in range(12)]
rho = pidx[(1, 2, 0, 3)]; P = [0, rho, mul[rho][rho]]
cos = [None] * 12; reps = []
for k in range(12):
    if cos[k] is None:
        for p in P: cos[mul[k][p]] = len(reps)
        reps.append(k)
LV = 5
def E_short(u, a, b):
    ui = inv[u]; c = 0
    for cc in range(4):
        c2 = cos[mul[ui][reps[cc]]]; va = a[cc]; vb = b[c2]
        if va < 12:
            if vb < 12 and mul[u][vb] == va: c += 1
        elif va == vb: c += 1
    return c
def E_row(u, a, b):
    ui = inv[u]
    c = sum(1 for g in range(12) if a[g] == b[mul[ui][g]])
    return c + E_short(u, a[12:16], b[12:16]) + E_short(u, a[16:20], b[16:20])
def ok_pair(a, b):
    return all(a[i] != b[i] for i in range(20)) and all(E_row(u, a, b) == 4 for u in range(1, 12))
rows = [list(map(int, l.split())) for l in open("reps_20.txt") if l.strip()]
U = list(range(1, 12))
# all long parts as base-5 digits
N = 5 ** 12
for ri in map(int, sys.argv[1:]):
    r1 = rows[ri]
    L1 = np.array(r1[:12])
    # short options per orbit
    vals = [[k for k in range(12) if cos[k] == c] + [12, 13] for c in range(4)]
    sh = []
    for o in range(2):
        s1 = r1[12 + 4 * o: 16 + 4 * o]
        lst = []
        for op in itertools.product(*vals):
            if any(op[c] == s1[c] for c in range(4)): continue
            d = [E_short(u, op, op) for u in U]; cc = [E_short(u, s1, op) for u in U]
            lst.append((op, d, cc))
        sh.append(lst)
    table = {}
    for oa, da, ca in sh[0]:
        for ob, db, cb in sh[1]:
            v = tuple(x + y for x, y in zip(da + ca, db + cb))
            if max(v) <= 4: table.setdefault(v, []).append(oa + ob)
    total = []
    CH = 5 ** 10
    for blk in range(25):
        idx = np.arange(blk * CH, (blk + 1) * CH, dtype=np.int64)
        A = np.empty((CH, 12), dtype=np.int8)
        t = idx.copy()
        for g in range(12): A[:, g] = t % 5; t //= 5
        keep = np.all(A != L1[None, :], axis=1)
        A = A[keep]
        if len(A) == 0: continue
        cols = []
        for u in U:
            ui = inv[u]
            perm = [mul[ui][g] for g in range(12)]
            cols.append((A == A[:, perm]).sum(axis=1))
        for u in U:
            # C(u) = #{g : L1[g] == L2[u^-1 g]}
            ui = inv[u]
            perm = [mul[ui][g] for g in range(12)]
            cols.append((L1[None, :] == A[:, perm]).sum(axis=1))
        M = np.stack(cols, axis=1)
        good = np.all(M <= 4, axis=1)
        A = A[good]; M = M[good]
        for a, m in zip(A, M):
            need = tuple(int(4 - x) for x in m)
            for s in table.get(need, []):
                total.append(list(map(int, a)) + list(s))
    for r in total: assert ok_pair(r1, r) and all(E_row(u, r, r) == 4 for u in U)
    n3 = sum(1 for i in range(len(total)) for j in range(i + 1, len(total)) if ok_pair(total[i], total[j]))
    print(f"rep {ri} n2 {len(total)} n3 {n3}", flush=True)
