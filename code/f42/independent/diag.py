import time, sys
from pysat.solvers import Solver
from model import Model
def run(desc, **kw):
    M = Model(20, 7, 3).build(**kw)
    with Solver(name='cadical195', bootstrap_with=M.cl) as S:
        t0=time.time(); r = S.solve(); st=S.accum_stats()
    print(desc, 'SAT' if r else 'UNSAT', round(time.time()-t0,1), 'conflicts', st.get('conflicts'), flush=True)
for k in range(1,7):
    run('only k=%d, rep m only' % k, ks=[k], reps=[0])
run('no (5)', ks=[])
