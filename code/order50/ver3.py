# ver3.py -- independent check of row3.cpp by a SAT solver (CaDiCaL through python-sat).
# Variables x[j][g], j = column (8), g in H = Z10 x Z5 (50): "g is in the cell j of row 3".
# Clauses: (cross) for eps = 1,2 and every g in H exactly one (j, x) with x - d = g, d in D_(eps,j);
#          (ii) per block b and key k exactly one element (U-block: key v = h mod 5; V-block: key lam + c v);
#          (z)  x and x + z not in the same cell.
# The condition "differences inside the cells all different" is NOT used (weaker than row3.cpp), so UNSAT here implies 0 rows 3.
# Usage: python ver3.py rows1.txt row2.sol [all]    (default: one representative per row-1 line and gauge class as row3.cpp; "all": every SOL line)
import sys
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
lines = open(sys.argv[1]).read().split('\n')
allsol = len(sys.argv) > 3
Q, U = (int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (5, 5)   # control: q = u = 2 (then all models are counted)
def sub(x, d): return ((x[0] - d[0]) % (2 * Q), (x[1] - d[1]) % U)
H = [(h, l) for h in range(2 * Q) for l in range(U)]; NH = len(H)
var = {(j, x): 1 + j * NH + i for j in range(8) for i, x in enumerate(H)}
npairs = nsat = 0
for s in open(sys.argv[2]):
    if not s.startswith('SOL'): continue
    t = s.split(); ln = int(t[1])
    a, b, c = lines[ln - 1].split('|'); cc = [int(x) for x in b.split()]
    D1 = [[tuple(int(y) for y in e.split('.')) for e in cell.split()] for cell in c.split(';')]
    D2 = [[] for _ in range(8)]
    for e in t[2:]:
        j, r = e.split(':'); D2[int(j)].append(tuple(int(y) for y in r.split('.')))
    if not allsol:
        f = next(D2[j][0] for j in range(8) if D2[j])
        if f[1] != 0 or f[0] >= Q: continue
    cl = []
    top = 400
    def exactly1(lits):
        global top
        if not lits: cl.append([]); return
        cl.append(list(lits))
        for i in range(len(lits)):
            for k in range(i + 1, len(lits)): cl.append([-lits[i], -lits[k]])
    for D in (D1, D2):
        cover = {g: [] for g in H}
        for j in range(8):
            for x in H:
                gs = [sub(x, d) for d in D[j]]
                if len(set(gs)) < len(gs): cl.append([-var[(j, x)]]); continue
                for g in gs: cover[g].append(var[(j, x)])
        for g in H: exactly1(sorted(set(cover[g])))
    for bq in range(4):
        keys = {k: [] for k in range(Q)}
        for j in (2 * bq, 2 * bq + 1):
            for x in H:
                k = x[0] % Q if cc[j] < 0 else (x[1] + cc[j] * (x[0] % Q)) % U
                keys[k].append(var[(j, x)])
        for k in range(Q): exactly1(keys[k])
    for j in range(8):
        for x in H:
            y = ((x[0] + Q) % (2 * Q), x[1])
            if x < y: cl.append([-var[(j, x)], -var[(j, y)]])
    with Cadical153(bootstrap_with=cl) as S:
        r = S.solve()
        if r and Q == 2:
            nm = 0
            while S.solve():
                m = [v for v in S.get_model() if 0 < v <= 8 * NH]; nm += 1
                print('MODEL', ' '.join('%d:%d.%d' % ((v - 1) // NH, H[(v - 1) % NH][0], H[(v - 1) % NH][1]) for v in m))
                S.add_clause([-v for v in m] + [v for v in range(1, 8 * NH + 1) if v not in m])
            print('models', nm)
    npairs += 1; nsat += bool(r)
    print('P', ln, 'SAT' if r else 'UNSAT', flush=True)
print('TOTAL pairs', npairs, 'SAT', nsat)
