"""|S| = 63 (n = 20) pipeline: S63 candidate A -> all Z3-symmetric Heis matrices M (z3sym.solve, no cap)
-> classes of M under the moves that keep the K3 problem (equiv below) -> k3x5.exe on one M per class.
Verdict per candidate: 'contradiction' (no M, or every class gives a contradiction at the K3 level),
'survives' (some M has a K3 lift), 'undecided' (node limit).
Equivalence (each move maps K3 lifts to K3 lifts, see NOTES.md §2):
  b'[pi(i)][rho(j)][d] = b[i][j][f*d + c_j - r_i]   (pi, rho permutations, f = +-1, r, c in Z3).
usage: python -I pipeline.py start stop step [nodelimit]   (resumable: pipe20_done_<step>_<start%step>.txt; log pipe_<...>.log)"""
import sys, os, time, subprocess, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import z3sym20 as z3sym
NR = 6
HERE = os.path.dirname(os.path.abspath(__file__))
EXE = os.path.join(HERE, "k3x5.exe")

def cellcls(t, f):
    """class of a triple under cyclic shifts (after the flip f)"""
    if f == -1: t = (t[0], t[2], t[1])
    return min(t[k:] + t[:k] for k in range(3))

def shifts(t, t2, f):
    """all s in Z3 with t2[d] = t[f*d + s] for all d"""
    return [s for s in range(3) if all(t2[d] == t[(f * d + s) % 3] for d in range(3))]

def invariant(b):
    rows = sorted(tuple(sorted(min(cellcls(b[i][j], 1), cellcls(b[i][j], -1)) for j in range(NR))) for i in range(NR))
    cols = sorted(tuple(sorted(min(cellcls(b[i][j], 1), cellcls(b[i][j], -1)) for i in range(NR))) for j in range(NR))
    return (tuple(rows), tuple(cols))

def equiv(b, b2):
    """is there (pi, rho, f, r, c) with b2[pi i][rho j][d] = b[i][j][f d + c_j - r_i] ?  (exact search)"""
    for f in (1, -1):
        C = [[cellcls(b[i][j], f) for j in range(NR)] for i in range(NR)]
        C2 = [[cellcls(b2[i][j], 1) for j in range(NR)] for i in range(NR)]
        pi = [None] * NR; used = [False] * NR
        def colmatch(cand, j, rho, usedc):
            if j == NR: yield list(rho); return
            for j2 in cand[j]:
                if not usedc[j2]:
                    usedc[j2] = True; rho[j] = j2
                    yield from colmatch(cand, j + 1, rho, usedc)
                    usedc[j2] = False
        def solve_shifts(rho):
            # r_0 = 0 (a common shift of all r and c changes nothing)
            S = [[shifts(b[i][j], b2[pi[i]][rho[j]], f) for j in range(NR)] for i in range(NR)]   # allowed c_j - r_i
            for r0 in [0]:
                cs = [set(S[0][j]) for j in range(NR)]          # c_j - 0
                def rec(j, c):
                    if j == NR:
                        for i in range(1, NR):
                            if not any(all((c[jj] - ri) % 3 in S[i][jj] for jj in range(NR)) for ri in range(3)): return False
                        return True
                    for cj in cs[j]:
                        c.append(cj)
                        if rec(j + 1, c): return True
                        c.pop()
                    return False
                if rec(0, []): return True
            return False
        def rows(i, cand):
            if i == NR:
                for rho in colmatch(cand, 0, [None] * NR, [False] * NR):
                    if solve_shifts(rho): return True
                return False
            for i2 in range(NR):
                if used[i2] or sorted(C[i]) != sorted(C2[i2]): continue
                nc = [[j2 for j2 in cand[j] if C2[i2][j2] == C[i][j]] for j in range(NR)]
                if any(not x for x in nc): continue
                used[i2] = True; pi[i] = i2
                if rows(i + 1, nc): return True
                used[i2] = False
            return False
        if rows(0, [list(range(NR)) for _ in range(NR)]): return True
    return False

def classes(Ms):
    buckets = {}
    for b in Ms: buckets.setdefault(invariant(b), []).append(b)
    reps = []
    for key, lst in buckets.items():
        cl = []
        for b in lst:
            if not any(equiv(b, r) for r in cl): cl.append(b)
        reps += cl
    return reps

def to_b(rows):
    return [[tuple(rows[i][3 * j + d] for d in range(3)) for j in range(NR)] for i in range(NR)]

if __name__ == "__main__":
    start, stop, step = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    nodelimit = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 11
    cands = z3sym.load(); tag = f"{step}_{start % step}"
    donef = os.path.join(HERE, f"pipe20_done_{tag}.txt"); logf = os.path.join(HERE, f"pipe20_{tag}.log")
    done = set(int(l.split()[0]) for l in open(donef)) if os.path.exists(donef) else set()
    def log(s):
        with open(logf, "a") as f: f.write(s + "\n")
    import idle
    log(f"priority class = 0x{idle.PRIORITY:x} (pid {os.getpid()})")
    for k in range(start, min(stop, len(cands)), step):
        if k in done: continue
        t0 = time.time(); sols = []
        nsol, st = z3sym.solve(cands[k], sols.append, maxsol=10 ** 12)
        Ms = []
        for s in sols:
            rows = [list(map(int, r.split())) for r in s.split(" rows ", 1)[1].split("/")]
            Ms.append(to_b(rows))
        t1 = time.time()
        reps = classes(Ms) if Ms else []
        t2 = time.time()
        verdict = "contradiction"; nfound = nundec = 0
        if reps:
            inp = os.path.join(HERE, f"pipe20_in_{tag}.txt"); kd = os.path.join(HERE, f"pipe20_k3_{tag}_done.tmp")
            with open(inp, "w") as f:
                for q, b in enumerate(reps):
                    f.write(f"cand{k}_cls{q} | " + " / ".join(" ".join(str(b[i][j][d]) for j in range(NR) for d in range(3)) for i in range(NR)) + "\n")
            if os.path.exists(kd): os.remove(kd)
            # one M class at a time, stop at the first lift found
            for q in range(len(reps)):
                subprocess.run([EXE, inp, str(q), str(q + 1), "20", "1", str(nodelimit), kd, os.path.join(HERE, f"pipe20_k3_{tag}.log")], stdout=subprocess.DEVNULL, check=True)
                # take the verdict from the line of this class only (k3x5 skips a bad input line without writing one)
                mine = [l.split() for l in open(kd).read().splitlines() if l.split()[:2] == [str(q), f"cand{k}_cls{q}"]]
                if len(mine) != 1:
                    raise RuntimeError(f"k3x5 wrote {len(mine)} result lines for cand{k}_cls{q} (expected 1); see the k3x5 log")
                res = mine[0][2]
                if res not in ("found", "contradiction", "undecided"):
                    raise RuntimeError(f"unexpected k3x5 verdict {res!r} for cand{k}_cls{q}")
                if res == "found": nfound += 1; break
                if res == "undecided": nundec += 1
            verdict = "survives" if nfound else ("undecided" if nundec else "contradiction")
        msg = f"{k} {verdict} a0 {cands[k][1]} M {len(Ms)} classes {len(reps)} z3 {t1-t0:.1f}s cls {t2-t1:.1f}s k3 {time.time()-t2:.1f}s"
        log(msg)
        with open(donef, "a") as f: f.write(msg + "\n")
