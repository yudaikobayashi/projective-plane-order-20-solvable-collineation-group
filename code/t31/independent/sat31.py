# sat31.py -- second formulation: SAT (CaDiCaL via pysat) for the completion of a thick row from its S block.
# No walk classes and no exact cover: variables X[b][j][s][p] = "walk j of M block b has point p at position s".
#   (M)  per block b and twisted point q: exactly one (j, s) with X[b][j][s][q - c_b s]
#   (PO) per item (d, r, r', delta): pairs (X[b][j][s][(r,x)], X[b][j][s+d][(r', x+delta)]): exactly one if the item is
#        not covered by the S block, none if it is.
# Symmetry breaking: in every block, walk 0 has twisted point (0,0) at s = 0; walks 1..3 have their smallest twisted point
# at s = 0 and are ordered by it.
# Usage: python sat31.py classes FILE START END STEP LOG     (type (3,1), twists 0 0 0; resumable by LOG)
#        python sat31.py transpose FILE START END STEP LOG   (the same for the transposed blocks)
#        python sat31.py ctrl N LOG                          (N seeds from the z-rows of code/order50; must be SAT)
import sys, os, time, itertools
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

def pt(r, x): return 5 * r + x % 5
def cls(p): return p // 5
def xc(p): return p % 5
def item(d, p, q): return (d - 1) * 80 + cls(p) * 20 + cls(q) * 5 + (xc(q) - xc(p)) % 5

def check_row(walks, tw):
    """definition check: (S) for walks 0..3, (M) for blocks, (PO) for d = 1..4 by counting point pairs"""
    for s in range(5):
        if sorted(cls(walks[j][s]) for j in range(4)) != [0, 1, 2, 3]: return "S"
    for b in range(3):
        seen = set(pt(cls(walks[4 + 4 * b + j][s]), xc(walks[4 + 4 * b + j][s]) + tw[b] * s) for j in range(4) for s in range(5))
        if len(seen) != 20: return "M%d" % b
    for d in range(1, 5):
        cnt = {}
        for w in walks:
            for s in range(5):
                for x in range(5):
                    k = (pt(cls(w[s]), xc(w[s]) + x), pt(cls(w[(s + d) % 5]), xc(w[(s + d) % 5]) + x))
                    cnt[k] = cnt.get(k, 0) + 1
        if len(cnt) != 400 or any(v != 1 for v in cnt.values()): return "PO%d" % d
    return None

def solve(S, tw, want_model=False, fixed=()):
    pool = IDPool()
    X = lambda b, j, s, p: pool.id(("x", b, j, s, p))
    cl = []
    def exactly_one(lits):
        cl.append(list(lits))
        cl.extend(CardEnc.atmost(lits=list(lits), bound=1, vpool=pool, encoding=EncType.seqcounter).clauses)
    for b in range(3):
        for j in range(4):
            for s in range(5):
                exactly_one([X(b, j, s, p) for p in range(20)])
    T = lambda b, j, s, q: X(b, j, s, pt(cls(q), xc(q) - tw[b] * s))   # twisted point q at (b, j, s)
    for b in range(3):
        for q in range(20):
            exactly_one([T(b, j, s, q) for j in range(4) for s in range(5)])
    cov = {}
    for w in S:
        for s in range(5):
            for d in (1, 2):
                it = item(d, w[s], w[(s + d) % 5])
                assert it not in cov
                cov[it] = 1
    assert len(cov) == 40
    terms = {i: [] for i in range(160)}
    for b in range(3):
        for j in range(4):
            for s in range(5):
                for d in (1, 2):
                    for p in range(20):
                        for q in range(20):
                            a, c = X(b, j, s, p), X(b, j, (s + d) % 5, q)
                            it = item(d, p, q)
                            if it in cov:
                                cl.append([-a, -c])
                            else:
                                y = pool.id(("y", b, j, s, d, p, q))
                                cl += [[-y, a], [-y, c], [y, -a, -c]]
                                terms[it].append(y)
    for it in range(160):
        if it not in cov: exactly_one(terms[it])
    # symmetry breaking
    for b in range(3):
        cl.append([T(b, 0, 0, 0)])
        for j in range(1, 4):
            for q in range(20):
                for s in range(1, 5):
                    for q2 in range(q):
                        cl.append([-T(b, j, 0, q), -T(b, j, s, q2)])
            if j < 3:
                for q in range(20):
                    for q2 in range(q + 1):
                        cl.append([-T(b, j, 0, q), -T(b, j + 1, 0, q2)])
    for (b, j, w) in fixed:            # for the controls: some M walks given (walk j of block b; must respect the gauge)
        for s in range(5): cl.append([X(b, j, s, w[s])])
    with Cadical153(bootstrap_with=cl) as sol:
        r = sol.solve()
        st = sol.accum_stats()
        model = None
        if r:
            m = set(l for l in sol.get_model() if l > 0)
            walks = [list(w) for w in S]
            for b in range(3):
                for j in range(4):
                    walks.append([next(p for p in range(20) if X(b, j, s, p) in m) for s in range(5)])
            model = walks
        return r, st, len(cl), pool.top, model

def done_ids(log):
    d = set()
    if os.path.exists(log):
        for l in open(log):
            v = l.split()
            if v and v[0] == "C": d.add(int(v[1]))
    return d

def transpose(g):
    t = [[0] * 5 for _ in range(4)]
    for s in range(5):
        for j in range(4):
            p = g[j][s]; t[cls(p)][s] = pt(j, xc(p))
    return t

def zrows(n):
    Z = "../"   # inputs: ../rows1_a1.txt (gunzip ../rows1_a1.txt.gz) and ../../order50/row2_a1_all.sol
    r1 = open(Z + "rows1_a1.txt").read().split("\n")
    sols = [l for l in open(Z + "../order50/row2_a1_all.sol").read().split("\n") if l.startswith("SOL")]
    out, seen = [], set()
    for s in sols:
        v = s.split(); line = r1[int(v[1]) - 1]
        parts = line.split("|"); cs = [int(c) for c in parts[1].split()]
        el = [[] for _ in range(8)]
        for j, c in enumerate(parts[2].strip().split(";")):
            for e in c.split(): h, l = e.split("."); el[j].append((0, int(h), int(l)))
        for e in v[2:]:
            j, x = e.split(":"); h, l = x.split("."); el[int(j)].append((1, int(h), int(l)))
        lw = [[None] * 5 for _ in range(8)]; zw = [[None] * 5 for _ in range(8)]
        for j in range(8):
            for eps, h, l in el[j]:
                s_ = (5 - h % 5) % 5; e = h % 2
                lw[j][s_] = pt(2 * eps + e, l); zw[j][s_] = pt(2 * eps + 1 - e, l)
        w = []
        for b in range(4): w += [lw[2 * b], zw[2 * b], lw[2 * b + 1], zw[2 * b + 1]]
        tw = [(-cs[2 * b]) % 5 for b in range(1, 4)]
        key = (parts[0].strip(), tuple(tw))
        assert check_row(w, tw) is None
        if key in seen: continue
        seen.add(key); out.append((int(v[1]), key, w, tw))
        if len(out) >= n: break
    return out

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "ctrlfix":
        # the known row, normalised to the gauge (per block: walk containing twisted (0,0) first, rotated to s = 0; the other
        # walks rotated so that their smallest twisted point is at s = 0, ordered by it); blocks 0..NB-1 given, the rest free
        n, nb, log = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        with open(log, "a") as f:
            for idx, key, w, tw in zrows(n):
                norm = []
                for b in range(3):
                    c = tw[b]; ws = []
                    for j in range(4):
                        wj = w[4 + 4 * b + j]
                        T = [pt(cls(wj[s]), xc(wj[s]) + c * s) for s in range(5)]
                        t0_ = T.index(min(T)) if 0 not in T else T.index(0)
                        rot = [pt(cls(wj[(s + t0_) % 5]), xc(wj[(s + t0_) % 5]) + c * t0_) for s in range(5)]
                        ws.append((0 if 0 in T else 1, min(T), rot))
                    ws.sort()
                    norm.append([r for _, _, r in ws])
                walks = w[:4] + [x for b in range(3) for x in norm[b]]
                assert check_row(walks, tw) is None
                fixed = [(b, j, norm[b][j]) for b in range(nb) for j in range(4)]
                t0 = time.time()
                r, st, ncl, nv, model = solve(w[:4], tw, fixed=fixed)
                chk = check_row(model, tw) if r else "-"
                f.write("CTRLFIX row1#%d %s twists %s fixed blocks %d: %s conflicts %s check %s t %.1f\n"
                        % (idx, key[0], tw, nb, "SAT" if r else "UNSAT", st.get("conflicts"), chk, time.time() - t0)); f.flush()
    elif mode == "ctrl":
        n, log = int(sys.argv[2]), sys.argv[3]
        with open(log, "a") as f:
            for idx, key, w, tw in zrows(n):
                t0 = time.time()
                r, st, ncl, nv, model = solve(w[:4], tw)
                chk = check_row(model, tw) if r else "-"
                f.write("CTRL row1#%d %s twists %s: %s clauses %d vars %d conflicts %s check %s t %.1f\n"
                        % (idx, key[0], tw, "SAT" if r else "UNSAT", ncl, nv, st.get("conflicts"), chk, time.time() - t0)); f.flush()
    else:
        fn, a, b, step, log = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
        done = done_ids(log)
        with open(log, "a") as f:
            for line in open(fn):
                v = line.split(); i = int(v[0])
                if i < a or i >= b or (i - a) % step or i in done: continue
                g = [[int(v[4 + 5 * j + s]) for s in range(5)] for j in range(4)]
                if mode == "transpose": g = transpose(g)
                t0 = time.time()
                r, st, ncl, nv, model = solve(g, [0, 0, 0])
                chk = check_row(model, [0, 0, 0]) if r else "-"
                f.write("C %d %s conflicts %s check %s t %.1f\n" % (i, "SAT" if r else "UNSAT", st.get("conflicts"), chk, time.time() - t0)); f.flush()
            f.write("END %d %d %d\n" % (a, b, step))
