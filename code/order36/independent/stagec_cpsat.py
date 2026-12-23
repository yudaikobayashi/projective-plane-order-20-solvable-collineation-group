# Stage C as a CP-SAT model (second, independent implementation of the stage-C equations; LOG.md section 2).
# usage: python stagec_cpsat.py m bfile line_index group(Z6|S3) [timelimit_s] [workers]
# For m = 3 (n = 8) the model is at Q = K (z = 1); for m = 9 (n = 20) at Q = K/Z (z = 3).
import sys, time
from ortools.sat.python import cp_model


def group(name):
    # elements (a, b), index b*3 + a ; T = {b = 0}; u = (0,1)
    els = [(a, b) for b in range(2) for a in range(3)]
    idx = {e: i for i, e in enumerate(els)}
    def mul(x, y):
        (a, b), (c, d) = els[x], els[y]
        if name == 'Z6':
            return idx[((a + c) % 3, (b + d) % 2)]
        return idx[((a + (c if b == 0 else -c)) % 3, (b + d) % 2)]
    M = [[mul(x, y) for y in range(6)] for x in range(6)]
    inv = [next(y for y in range(6) if M[x][y] == 0) for x in range(6)]
    in_t = [els[x][1] == 0 for x in range(6)]
    return M, inv, in_t


def lam(a, b, n, z, in_t):
    o = []
    for w in range(6):
        t = in_t[w]
        if a >= 2 and b >= 2:
            o.append(((n if a == b else 0) + 2 * (z - 1)) if w == 0 else 2 * z)
        elif a >= 2 or b >= 2:
            o.append(2 * z)
        elif a == 0 and b == 0:
            o.append(n * z if t else 2 * z)
        elif a == 1 and b == 1:
            o.append(n if w == 0 else (0 if t else 2 * z))
        else:
            o.append(0 if t else 2 * z)
    return o


def main():
    m = int(sys.argv[1]); bfile = sys.argv[2]; li = int(sys.argv[3]); gname = sys.argv[4]
    tl = float(sys.argv[5]) if len(sys.argv) > 5 else 600.0
    workers = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    n = 2 * m + 2; r = m + 1; R = m + 3; z = (2 * m) // 6
    line = open(bfile).read().split('\n')[li].split()
    S = [list(map(int, line[0].split(',')))[i * r:(i + 1) * r] for i in range(r)]
    D = [list(map(int, line[1].split(',')))[i * r:(i + 1) * r] for i in range(r)]
    M, inv, in_t = group(gname)
    Tl = [x for x in range(6) if in_t[x]]; Ul = [x for x in range(6) if not in_t[x]]
    eps = [0] * R; eps[2] = 1; eps[3] = -1
    phi = eps[:]
    mdl = cp_model.CpModel()
    E = [[None] * R for _ in range(R)]  # each entry: list of 6 (int or IntVar)
    E[0][0] = [z] * 6
    E[0][1] = [0] * 6; E[1][0] = [0] * 6
    for j in range(2, R):
        E[0][j] = [z if (phi[j] == 1 and in_t[x]) or (phi[j] == -1 and not in_t[x]) else 0 for x in range(6)]
        E[j][0] = [z if (eps[j] == 1 and in_t[x]) or (eps[j] == -1 and not in_t[x]) else 0 for x in range(6)]
    def tot(i, j):
        if i == 1 and j == 1: return (1, 1)
        if i == 1: return {1: (0, 1), -1: (1, 0), 0: (1, 1)}[phi[j]]
        if j == 1: return {1: (0, 1), -1: (1, 0), 0: (1, 1)}[eps[i]]
        a, d = S[i - 2][j - 2], D[i - 2][j - 2]
        return ((a + d) // 2, (a - d) // 2)
    for i in range(1, R):
        for j in range(1, R):
            p, q = tot(i, j)
            vs = [mdl.NewIntVar(0, z, f'c{i}_{j}_{x}') for x in range(6)]
            mdl.Add(sum(vs[x] for x in Tl) == p)
            mdl.Add(sum(vs[x] for x in Ul) == q)
            E[i][j] = vs
    cache = {}
    def prod(u, v):
        if isinstance(u, int) or isinstance(v, int):
            return u * v
        key = (u.Index(), v.Index()) if u.Index() <= v.Index() else (v.Index(), u.Index())
        if key not in cache:
            w = mdl.NewIntVar(0, z * z, '')
            mdl.AddMultiplicationEquality(w, [u, v])
            cache[key] = w
        return cache[key]
    def isconst(e):
        return all(isinstance(t, int) for t in e)
    # (P)(a,b): sum_j w_j (E_aj^* E_bj)(w) = lam ; (L)(a,b): sum_i w_i (E_ia E_ib^*)(w) = lam
    for a in range(R):
        for b in range(a, R):
            for kind in ('P', 'L'):
                acc = [[] for _ in range(6)]
                const = [0] * 6
                for j in range(R):
                    X = E[a][j] if kind == 'P' else E[j][a]
                    Y = E[b][j] if kind == 'P' else E[j][b]
                    wgt = m if j == 0 else 1
                    for x in range(6):
                        for y in range(6):
                            w = M[inv[x]][y] if kind == 'P' else M[x][inv[y]]
                            t = prod(X[x], Y[y])
                            if isinstance(t, int):
                                const[w] += t  # divided below
                            else:
                                assert wgt == 1
                                acc[w].append(t)
                    if wgt != 1:
                        pass
                # constants: recompute with weights exactly
                const = [0] * 6
                for j in range(R):
                    X = E[a][j] if kind == 'P' else E[j][a]
                    Y = E[b][j] if kind == 'P' else E[j][b]
                    if isconst(X) and isconst(Y):
                        wgt = m if j == 0 else 1
                        cc = [0] * 6
                        for x in range(6):
                            for y in range(6):
                                w = M[inv[x]][y] if kind == 'P' else M[x][inv[y]]
                                cc[w] += X[x] * Y[y]
                        for w in range(6):
                            assert cc[w] % wgt == 0
                            const[w] += cc[w] // wgt
                    else:
                        # mixed constant*var terms were added to acc as linear expressions? handle here
                        pass
                L = lam(a, b, n, z, in_t)
                for w in range(6):
                    mdl.Add(sum(acc[w]) + const[w] == L[w])
    # mixed terms (const * var) are linear: prod() returned u*v (LinearExpr) which is not int -> appended to acc. ok.
    for i in range(1, R):
        for x in range(6):
            mdl.Add(sum(E[i][j][x] for j in range(2, R)) == z)
            mdl.Add(sum(E[k][i][x] for k in range(2, R)) == z)
    sol = cp_model.CpSolver()
    sol.parameters.max_time_in_seconds = tl
    sol.parameters.num_workers = workers
    t0 = time.time()
    st = sol.Solve(mdl)
    print(f'line={li} group={gname} status={sol.StatusName(st)} time={time.time() - t0:.1f}s products={len(cache)}', flush=True)


if __name__ == '__main__':
    main()
