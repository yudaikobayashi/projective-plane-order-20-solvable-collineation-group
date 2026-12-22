# Second implementation of the row-2 stage (Python, dict-of-sets Algorithm X), on the dumped rows 1.
# For every row 1: count row-2 solutions of (a) cross + transversal (then test the self condition),
# (b) cross only. Capped at CAP solutions per row.
import sys, os, ast, ctypes
if os.name == 'nt':
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
H = os.path.dirname(os.path.abspath(__file__))
name = sys.argv[1]
CAP = 1000
f = open(os.path.join(H, 'cases', name + '.txt')).read().split()
N = int(f[0]); n = int(f[1]); tab = [[int(f[2 + i * N + j]) for j in range(N)] for i in range(N)]
W = set(int(x) for x in f[2 + N * N:])
inv = [next(y for y in range(N) if tab[x][y] == 0) for x in range(N)]
cos = {}
k = 0
for x in range(N):
    if x not in cos:
        for w in W: cos[tab[x][w]] = k
        k += 1
t = k

def solve(X, Y, sol, out):
    if len(out) >= CAP: return
    if not X:
        out.append(list(sol)); return
    c = min(X, key=lambda c: len(X[c]))
    for r in list(X[c]):
        sol.append(r)
        cols = select(X, Y, r)
        solve(X, Y, sol, out)
        deselect(X, Y, r, cols)
        sol.pop()
        if len(out) >= CAP: return

def select(X, Y, r):
    cols = []
    for j in Y[r]:
        for i in X[j]:
            for k2 in Y[i]:
                if k2 != j: X[k2].remove(i)
        cols.append(X.pop(j))
    return cols

def deselect(X, Y, r, cols):
    for j in reversed(Y[r]):
        X[j] = cols.pop()
        for i in X[j]:
            for k2 in Y[i]:
                if k2 != j: X[k2].add(i)

def row2(row, trans):
    Y = {}
    items = [('e', g) for g in range(N) if g not in W]
    for j, B in enumerate(row):
        hit = {cos[a] for a in B}
        if trans:
            items += [('c', j, kk) for kk in range(t) if kk not in hit]
        for b in range(N):
            if cos[b] in hit: continue
            its = [('e', tab[inv[a]][b]) for a in B]
            if trans: its.append(('c', j, cos[b]))
            Y[(j, b)] = its
    X = {it: set() for it in items}
    for r, its in Y.items():
        for it in its:
            X[it].add(r)
    out = []
    solve(X, Y, [], out)
    return out

def self_ok(row, sol):
    D2 = [[] for _ in row]
    for (j, b) in sol: D2[j].append(b)
    coef = [0] * N
    for B in D2:
        for a in B:
            for b in B:
                coef[tab[inv[a]][b]] += 1
    return all(coef[x] == ((n if x == 0 else 0) if x in W else 1) for x in range(N))

rows = [ast.literal_eval(l.strip()) for l in open(os.path.join(H, 'rowsdump', name + '.rows'))]
a_rows = a_sols = b_rows = b_sols = full = 0
for row in rows:
    s = row2(row, True)
    a_rows += bool(s); a_sols += len(s)
    full += sum(1 for x in s if self_ok(row, x))
    s2 = row2(row, False)
    b_rows += bool(s2); b_sols += len(s2)
msg = f"{name}: rows1 {len(rows)} | cross+transversal: rows {a_rows}, sols {a_sols} | cross only: rows {b_rows}, sols {b_sols} | half arrays {full} (cap {CAP})"
print(msg)
open(os.path.join(H, 'rowsdump', name + '.xcheck'), 'w').write(msg + "\n")
