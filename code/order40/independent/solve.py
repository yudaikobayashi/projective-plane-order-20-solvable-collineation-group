# CNF を pysat の SAT ソルバーで解く。結果を out に書く(1 行目 SAT/UNSAT と秒数、SAT なら "i s j" の行)。
# 引数: cnf out solver nl ns q
import sys, time, os
from pysat.formula import CNF
from pysat.solvers import Solver
cnf_path, out, sname = sys.argv[1], sys.argv[2], sys.argv[3]
nl, ns, q = map(int, sys.argv[4:7])
if os.path.exists(out) and open(out).read().startswith(('SAT', 'UNSAT')):
    print('already done', out); sys.exit(0)
t0 = time.time()
f = CNF(from_file=cnf_path)
with Solver(name=sname, bootstrap_with=f.clauses) as s:
    r = s.solve()
    dt = time.time() - t0
    with open(out + '.tmp', 'w') as o:
        if r:
            o.write('SAT %.1f %s\n' % (dt, sname))
            m = s.get_model()
            for v in m:
                if 0 < v <= nl * ns * q:
                    t = v - 1
                    j = t % q; t //= q
                    sl = t % ns; i = t // ns
                    o.write('%d %d %d\n' % (i, sl, j))
        else:
            o.write('UNSAT %.1f %s\n' % (dt, sname))
    os.replace(out + '.tmp', out)
print(open(out).readline().strip())
