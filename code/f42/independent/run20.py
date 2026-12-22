"""Main run, n = 20, F42 (p = 7, g = 3).  Cubes on the kappa-fixed row m (row 0):
   m[A_1] in {0,1}   (a-label relabelling by the centraliser of pi; WLOG)
   m[D_1] in {0,1}   (D-label/row relabelling by the centraliser of sigma; WLOG)
   m[D_6] in 0..18
Each cube is solved by CaDiCaL 1.9.5; results are appended to done.txt (resumable).
Usage: python run20.py WORKERS
"""
import sys, time, ctypes, os
from multiprocessing import Pool

def idle():
    try:
        ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
    except Exception:
        pass

M = None
def init():
    global M
    idle()
    from model import Model
    M = Model(20, 7, 3).build()

def solve(cube):
    from pysat.solvers import Solver
    a1, d1, d6 = cube
    x0 = M.x[0]
    ass = [x0[M.ci[('A', 1)]][a1], x0[M.ci[('D', 1)]][d1], x0[M.ci[('D', 6)]][d6]]
    t0 = time.time()
    with Solver(name='cadical195', bootstrap_with=M.cl) as S:
        r = S.solve(assumptions=ass)
        arr = M.decode(S.get_model()) if r else None
        st = S.accum_stats()
    return cube, r, time.time() - t0, st.get('conflicts', -1), arr

if __name__ == '__main__':
    idle()
    W = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    cubes = [(a, d, e) for a in (0, 1) for d in (0, 1) for e in range(19)]
    done = set()
    if os.path.exists('done.txt'):
        for line in open('done.txt'):
            f = line.split()
            done.add(tuple(map(int, f[:3])))
    todo = [c for c in cubes if c not in done]
    print('cubes', len(cubes), 'done', len(done), 'todo', len(todo), flush=True)
    with Pool(W, initializer=init) as pool:
        for cube, r, dt, conf, arr in pool.imap_unordered(solve, todo):
            with open('done.txt', 'a') as f:
                f.write('%d %d %d %s %.1f %d\n' % (*cube, 'SAT' if r else 'UNSAT', dt, conf))
            if r:
                with open('sat_found.txt', 'a') as f:
                    f.write(repr((cube, arr)) + '\n')
            with open('progress.txt', 'w') as f:
                n = sum(1 for _ in open('done.txt'))
                f.write('%d / %d cubes done (%.1f%%)\n' % (n, len(cubes), 100.0 * n / len(cubes)))
            print(cube, 'SAT' if r else 'UNSAT', round(dt, 1), conf, flush=True)
