"""Non-vacuity test for n=20: relaxed instances (only some k in the meeting condition) must be satisfiable,
and the solution is checked directly."""
import sys, time
from pysat.solvers import Solver
from model import Model, check_array
for ks in [[1], [1, 2], [1, 3]]:
    M = Model(20, 7, 3).build(ks=ks)
    with Solver(name='cadical195', bootstrap_with=M.cl) as S:
        t0 = time.time(); r = S.solve()
        msg = ''
        if r:
            arr = M.decode(S.get_model()); bad = check_array(M, arr)
            kinds = {}
            for b in bad: kinds[(b[0], b[3] if b[0] == 'meet' else None)] = kinds.get((b[0], b[3] if b[0] == 'meet' else None), 0) + 1
            msg = 'violations outside the kept ks: %s; any in kept ks: %s' % (sorted(kinds.items()), any(b[0] != 'meet' or b[3] in ks for b in bad))
        print('ks', ks, 'vars', M.nv, 'SAT' if r else 'UNSAT', round(time.time() - t0, 1), 's', msg, flush=True)
