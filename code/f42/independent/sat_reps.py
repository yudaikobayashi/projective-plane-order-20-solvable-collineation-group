"""Third check: for each of the 229 representatives R of the first orbit (from clique.rs search2, m = (1,1,4)),
run CaDiCaL on the full CNF of model.py with m and row 1 = R as assumptions. Resumable (sat_reps_done.txt).
usage: python sat_reps.py WORKERS [CONFLICT_BUDGET]"""
import sys, time, os, ctypes
from multiprocessing import Pool
def idle():
    try: ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
    except Exception: pass
M = None; MROW = [1, 2, 3, 3, 2, 1, 0, 1, 2, 6, 3, 5, 4, 0, 4, 5, 3, 6, 2, 1]
def init():
    global M
    idle()
    from model import Model
    M = Model(20, 7, 3).build()
def solve(job):
    from pysat.solvers import Solver
    i, rep, budget = job
    ass = [M.x[0][c][MROW[c]] for c in range(20)] + [M.x[1][c][rep[c]] for c in range(20)]
    t0 = time.time()
    with Solver(name='cadical195', bootstrap_with=M.cl) as S:
        if budget: S.conf_budget(budget); r = S.solve_limited(assumptions=ass)
        else: r = S.solve(assumptions=ass)
        conf = S.accum_stats().get('conflicts', -1)
    return i, r, time.time() - t0, conf
if __name__ == '__main__':
    idle()
    W = int(sys.argv[1]); budget = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    reps = [list(map(int, l.split()[1:])) for l in open('reps_20_m114.txt')]
    done = set(int(l.split()[0]) for l in open('sat_reps_done.txt')) if os.path.exists('sat_reps_done.txt') else set()
    jobs = [(i, r, budget) for i, r in enumerate(reps) if i not in done]
    print('reps', len(reps), 'todo', len(jobs), flush=True)
    with Pool(W, initializer=init) as pool:
        for i, r, dt, conf in pool.imap_unordered(solve, jobs):
            res = {True: 'SAT', False: 'UNSAT', None: 'UNDECIDED'}[r]
            if r is not None:
                with open('sat_reps_done.txt', 'a') as f: f.write('%d %s %.1f %d\n' % (i, res, dt, conf))
            print(i, res, round(dt, 1), conf, flush=True)
