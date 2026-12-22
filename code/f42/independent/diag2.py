import time
from pysat.solvers import Solver
from model import Model
def run(desc, **kw):
    M = Model(20, 7, 3).build(**kw)
    with Solver(name='cadical195', bootstrap_with=M.cl) as S:
        t0=time.time(); r = S.solve(); st=S.accum_stats()
        if r:
            arr = M.decode(S.get_model()); print('   m row:', arr[0])
    print(desc, 'SAT' if r else 'UNSAT', round(time.time()-t0,1), 'conflicts', st.get('conflicts'), flush=True)
run('m only, all k', reps=[0])
for r in [1,4,7,10,13,16]:
    run('rep %d only, all k' % r, reps=[r])
