"""SAT tests on PG(2,32): (a) the real array satisfies the CNF; (b) planted: hide some row-orbits and let the
solver recover them, counting all solutions; (c) perturbed array is rejected by check_array."""
import json, sys, time
from pysat.solvers import Solver
from model import Model, check_array
D = json.load(open('pg32_array.json')); rows = D['rows']
M = Model(32, 11, D['g']).build()
print('vars', M.nv, 'clauses', len(M.cl), flush=True)
def lits(vs):
    return [M.x[v][ci][rows[v][ci]] for v in vs for ci in range(len(M.cols))]
q = M.q
orbit = lambda o: [0] if o < 0 else list(range(1 + q * o, 1 + q * o + q))
with Solver(name='cadical195', bootstrap_with=M.cl) as S:
    t0 = time.time(); print('(a) real array as assumptions:', S.solve(assumptions=lits(range(31))), round(time.time()-t0, 1), flush=True)
for hide in [[5], [4, 5], [3, 4, 5], [2, 3, 4, 5]]:
  with Solver(name='cadical195', bootstrap_with=M.cl) as S:
        keep = [v for o in range(-1, 6) if o not in hide for v in orbit(o)]
        t0 = time.time(); sols = 0; same = 0
        while S.solve(assumptions=lits(keep)):
            arr = M.decode(S.get_model()); sols += 1
            assert not check_array(M, arr)
            if arr == rows: same += 1
            hid = [v for o in hide for v in orbit(o)]
            S.add_clause([-M.x[v][ci][arr[v][ci]] for v in hid for ci in range(len(M.cols))])
            if sols > 50: break
        print('(b) hide orbits', hide, ': solutions', sols, 'equal to real', same, round(time.time()-t0, 1), 's', flush=True)
bad = [r[:] for r in rows]; ci = M.ci[('D', 3)]
bad[1][ci], bad[2][ci] = bad[2][ci], bad[1][ci]
print('(c) perturbed array violations:', len(check_array(M, bad)))
