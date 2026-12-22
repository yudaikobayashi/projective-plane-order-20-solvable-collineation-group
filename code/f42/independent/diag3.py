import time
from pysat.solvers import Solver
from model import Model
from itertools import combinations
def run(desc, solver='cadical195', **kw):
    M = Model(20, 7, 3).build(**kw)
    with Solver(name=solver, bootstrap_with=M.cl) as S:
        t0=time.time(); r = S.solve(); st=S.accum_stats()
    print(desc, solver, 'SAT' if r else 'UNSAT', round(time.time()-t0,1), 'conflicts', st.get('conflicts'), flush=True)
    return r
run('full')
run('full', solver='glucose4')
run('full', solver='minisat22')
reps=[0,1,4,7,10,13,16]
for a,b in combinations(reps,2):
    run('reps %d,%d' % (a,b), reps=[a,b])
