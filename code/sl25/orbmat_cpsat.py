"""orbmat_cpsat.py -- generic orbit-matrix test (independent of osearch's search).
Reads an osearch input file (group, point G-set, line orbits with stabilizers K_J).
Unknowns a[i][J] = number of points of point orbit i on the base line of orbit J.
Constraints (all necessary for a projective plane of order n):
  a[i][J] is a sum of K_J-orbit sizes on point orbit i,
  sum_i a[i][J] = n+1,
  b[i][J] = |L_J| a[i][J] / |O_i| is an integer (lines of orbit J through a point of O_i),
  sum_J b[i][J] = n+1,
  sum_J b[i][J] a[k][J] = |O_k| + n [i=k]   (pairs through a point of O_i),
  sum_i a[i][J] b[i][J'] = |L_J'| + n [J=J'] (dual).
usage: python orbmat_cpsat.py input [enumerate]
"""
import sys, ctypes
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass
from ortools.sat.python import cp_model

def read(fn):
    tok = open(fn).read().split()
    it = iter(tok)
    n, G, P, M, piv = (int(next(it)) for _ in range(5))
    mul = [[int(next(it)) for _ in range(G)] for _ in range(G)]
    act = [[int(next(it)) for _ in range(P)] for _ in range(G)]
    lines = []
    for _ in range(M):
        k = int(next(it)); K = [int(next(it)) for _ in range(k)]
        c = int(next(it)); pre = [int(next(it)) for _ in range(c)]
        cl = int(next(it))
        lines.append(K)
    return n, G, P, act, lines

def main():
    fn = sys.argv[1]; enum = len(sys.argv) > 2
    n, G, P, act, lines = read(fn)
    # point orbits
    orb = [-1] * P; orbs = []
    for p in range(P):
        if orb[p] >= 0: continue
        o = sorted({act[g][p] for g in range(G)})
        for x in o: orb[x] = len(orbs)
        orbs.append(o)
    Osz = [len(o) for o in orbs]
    Lsz = [G // len(K) for K in lines]
    assert sum(Lsz) == P, (sum(Lsz), P)
    # allowed values
    allowed = []
    for i, o in enumerate(orbs):
        row = []
        for K in lines:
            seen = set(); sizes = []
            for x in o:
                if x in seen: continue
                ko = {act[k][x] for k in K}; seen |= ko; sizes.append(len(ko))
            vals = {0}
            for s in sizes:
                vals |= {v + s for v in vals if v + s <= n + 1}
            row.append(sorted(v for v in vals if (Lsz[len(row)] * v) % Osz[i] == 0))
        allowed.append(row)
    m = cp_model.CpModel()
    I, J = len(orbs), len(lines)
    a = [[m.NewIntVarFromDomain(cp_model.Domain.FromValues(allowed[i][j]), f'a{i}_{j}') for j in range(J)] for i in range(I)]
    b = [[m.NewIntVar(0, n + 1, f'b{i}_{j}') for j in range(J)] for i in range(I)]
    for i in range(I):
        for j in range(J):
            m.Add(Lsz[j] * a[i][j] == Osz[i] * b[i][j])
    for j in range(J): m.Add(sum(a[i][j] for i in range(I)) == n + 1)
    for i in range(I): m.Add(sum(b[i][j] for j in range(J)) == n + 1)
    prod = {}
    def pr(i, j, k):  # b[i][j]*a[k][j]
        key = (i, j, k)
        if key not in prod:
            v = m.NewIntVar(0, (n + 1) ** 2, f'p{i}_{j}_{k}')
            m.AddMultiplicationEquality(v, [b[i][j], a[k][j]]); prod[key] = v
        return prod[key]
    for i in range(I):
        for k in range(I):
            m.Add(sum(pr(i, j, k) for j in range(J)) == Osz[k] + (n if i == k else 0))
    for j in range(J):
        for j2 in range(J):
            # sum_i a[i][j] b[i][j2]
            m.Add(sum(pr(i, j2, i) if j == j2 else _p2(m, a, b, i, j, j2, n, prod) for i in range(I)) == Lsz[j2] + (n if j == j2 else 0))
    s = cp_model.CpSolver()
    s.parameters.max_time_in_seconds = 600
    print(f'{fn}: point orbits {Osz}, line orbits {Lsz}')
    if enum:
        s.parameters.enumerate_all_solutions = True
        s.parameters.num_search_workers = 1
        class CB(cp_model.CpSolverSolutionCallback):
            def __init__(s2): super().__init__(); s2.c = 0
            def on_solution_callback(s2):
                s2.c += 1
                if s2.c <= 3:
                    print('  sol', [[s2.Value(a[i][j]) for j in range(J)] for i in range(I)])
        cb = CB(); st = s.Solve(m, cb)
        print('status', s.StatusName(st), 'orbit matrices', cb.c)
    else:
        s.parameters.num_search_workers = 2
        st = s.Solve(m)
        print('status', s.StatusName(st))
        if st in (cp_model.OPTIMAL, cp_model.FEASIBLE):
            print('  example', [[s.Value(a[i][j]) for j in range(J)] for i in range(I)])

def _p2(m, a, b, i, j, j2, n, prod):
    key = ('d', i, j, j2)
    if key not in prod:
        v = m.NewIntVar(0, (n + 1) ** 2, f'q{i}_{j}_{j2}')
        m.AddMultiplicationEquality(v, [a[i][j], b[i][j2]]); prod[key] = v
    return prod[key]

if __name__ == '__main__':
    main()
