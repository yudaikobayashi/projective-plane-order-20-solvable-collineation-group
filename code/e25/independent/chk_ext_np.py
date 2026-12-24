# ext の別検算(Python + numpy、別の分け方): 左 = 列ブロック 0,1(10 か所、(0,0) を含む)、右 = 列ブロック 2,3。
# 行 1 の一覧から item を選び、f(0,0) = v(v = 0..3)で既存の 20 個の関数と 5 か所ずつ一致する f の個数と、
# そのうち自己相関が合う個数を数え、Rust の e2.log と比べる。
import sys, itertools, random
import numpy as np

perms = list(itertools.permutations(range(4)))
H = 5

def funcs(arr):
    out = []
    for row in arr:
        for u in range(H):
            for i in range(4):
                out.append([perms[row[b][(k - u) % H]][i] for b in range(4) for k in range(H)])
    return np.array(out, dtype=np.int8)  # (20t, 20)

def all_assign(npos):
    return np.array(list(itertools.product(range(4), repeat=npos)), dtype=np.int8)

A10 = all_assign(10)
A9 = all_assign(9)

def counts(assign, F, pos):
    c = np.zeros((assign.shape[0], F.shape[0]), dtype=np.int16)
    for d, p in enumerate(pos):
        c += (assign[:, d][:, None] == F[:, p][None, :])
    return c

def encode(c):
    w = (8 ** np.arange(c.shape[1], dtype=np.int64))
    return (c.astype(np.int64) * w).sum(axis=1)

def run_item(arr):
    F = funcs(arr)
    nf = F.shape[0]
    assert nf <= 21
    right = list(range(10, 20))
    cr = counts(A10, F, right)
    okr = (cr <= 5).all(axis=1)
    kr = encode(cr[okr]); ar = A10[okr]
    order = np.argsort(kr); kr = kr[order]; ar = ar[order]
    res = []
    for v in range(4):
        left = list(range(1, 10))
        cl = counts(A9, F, left) + (F[:, 0] == v)[None, :]
        okl = (cl <= 5).all(axis=1)
        need = encode(5 - cl[okl]); al = A9[okl]
        lo = np.searchsorted(kr, need, 'left'); hi = np.searchsorted(kr, need, 'right')
        nc = 0; na = 0
        for i in np.nonzero(hi > lo)[0]:
            for j in range(lo[i], hi[i]):
                f = np.concatenate([[v], al[i], ar[j]]).astype(np.int8)
                assert ((F == f[None, :]).sum(axis=1) == 5).all()
                nc += 1
                fr = f.reshape(4, 5)
                if all((fr == np.roll(fr, u, axis=1)).sum() == 5 for u in range(1, 5)): na += 1
        res.append((nc, na))
    return res

if __name__ == "__main__":
    rows_file, log_file, nsample, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    lines = [l.split() for l in open(rows_file)]
    log = {}
    for l in open(log_file):
        x = l.split()
        log[int(x[0])] = (list(map(int, x[2:6])), list(map(int, x[7:11])))
    rng = random.Random(seed)
    items = rng.sample(sorted(log), min(nsample, len(log)))
    bad = 0
    for it in items:
        xs = list(map(int, lines[it]))
        arr = [[xs[b * 5:(b + 1) * 5] for b in range(4)]]
        res = run_item(arr)
        rc, ra = log[it]
        mine_c = [r[0] for r in res]; mine_a = [r[1] for r in res]
        # Rust は v = 0 の自己相関の候補が無いと v = 1..3 を数えない(記録は 0)
        ok = mine_c[0] == rc[0] and mine_a[0] == ra[0] and (ra[0] == 0 or (mine_c == rc and mine_a == ra))
        if not ok: bad += 1
        print(it, "py", mine_c, mine_a, "rust", rc, ra, "OK" if ok else "DIFF", flush=True)
    print("items", len(items), "diff", bad)
