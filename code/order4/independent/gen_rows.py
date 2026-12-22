# Independent re-check of notes/order4.md §5 and §7 (transversal-array models).
# Builds cells (transversals of Omega), counts valid rows exactly, finds row-1 orbit reps,
# and writes the input file for rowsearch.cpp.
import sys, itertools, collections
import psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
from grp import *

which = sys.argv[1]
if which == 'Z4xZ4':
    N, tab, inv, idx = Z4xZ4(); Om = {idx[(0,0)], idx[(2,0)], idx[(0,2)], idx[(2,2)]}; k = 5
elif which == 'Z4sZ4':
    N, tab, inv, idx = Z4sZ4(); Om = {idx[(0,0)], idx[(2,0)], idx[(0,2)], idx[(2,2)]}; k = 5
elif which == 'Z2xZ10':
    N, tab, inv, idx = Z2xZ10(); Om = {idx[(a,b)] for a in range(2) for b in (0,5)}; k = 4
check_group(N, tab)
Oml = sorted(Om)
# Omega normal & is the set of involutions + 1 (sanity)
assert all(tab[tab[g][w]][inv[g]] in Om for g in range(N) for w in Om)
cosets = []
seen = set()
for g in range(N):
    if g in seen: continue
    c = sorted(tab[g][w] for w in Oml); cosets.append(c); seen |= set(c)
cells = [tuple(sorted(t)) for t in itertools.product(*cosets)]
C = len(cells)
cellidx = {c: i for i, c in enumerate(cells)}
print(which, 'N', N, 'cosets', len(cosets), 'cells', C)

def prod(A, B):  # coefficient vector of A^{-1} B
    v = [0]*N
    for a in A:
        for b in B:
            v[tab[inv[a]][b]] += 1
    return v

selfT = [5 if g not in Om else 0 for g in range(N)]; selfT[0] = 20
# self positions: one per inverse pair outside Omega
spos = []
for g in range(N):
    if g in Om: continue
    if inv[g] in spos: continue
    spos.append(g)
selfv = [tuple(prod(c, c)[g] for g in spos) for c in cells]
# sanity: Omega part of T^-1T is |T|*1
for c in cells:
    v = prod(c, c)
    assert v[0] == len(c) and all(v[w] == 0 for w in Om if w)

# exact number of ordered valid rows by DP over cells
target = tuple(5 for _ in spos)
dp = collections.Counter({tuple(0 for _ in spos): 1})
for step in range(k):
    nd = collections.Counter()
    for s, cnt in dp.items():
        for v in set(selfv):
            pass
    # group cells by self vector to speed up
    byv = collections.Counter(selfv)
    nd = collections.Counter()
    for s, cnt in dp.items():
        for v, m in byv.items():
            t = tuple(a+b for a, b in zip(s, v))
            if max(t) <= 5:
                nd[t] += cnt*m
    dp = nd
nrows = dp.get(target, 0)
print('ordered valid rows (out of %d^%d):' % (C, k), nrows)

# left classes
def lshift(b, c): return tuple(sorted(tab[b][x] for x in c))
def rshift(c, a): return tuple(sorted(tab[x][a] for x in c))
cls = {}
reps = []
for c in cells:
    if c in cls: continue
    r = len(reps); reps.append(c)
    for b in range(N): cls[lshift(b, c)] = r
R = len(reps)
print('left classes', R)
# valid multisets of classes
repv = [selfv[cellidx[c]] for c in reps]
valid = []
for ms in itertools.combinations_with_replacement(range(R), k):
    s = [0]*len(spos)
    for r in ms:
        for i, x in enumerate(repv[r]): s[i] += x
    if all(x == 5 for x in s): valid.append(ms)
print('valid class multisets', len(valid))
if not valid:
    sys.exit(0)
auts = automorphisms(N, tab)
print('|Aut|', len(auts))
def canon(ms):
    best = None
    for phi in auts:
        for a in range(N):
            img = tuple(sorted(cls[rshift(tuple(sorted(phi[x] for x in reps[r])), a)] for r in ms))
            if best is None or img < best: best = img
    return best
orb = collections.Counter(canon(ms) for ms in valid)
print('row-1 orbits under Aut x right shifts:', len(orb))
row1 = sorted(orb)
# write input file
with open('in_%s.txt' % which.lower(), 'w') as f:
    f.write('%d %d %d\n' % (N, C, k))
    for g in range(N): f.write(' '.join(map(str, tab[g])) + '\n')
    f.write(' '.join(map(str, inv)) + '\n')
    for c in cells: f.write('%d %s\n' % (len(c), ' '.join(map(str, c))))
    f.write('%d %s\n' % (len(spos), ' '.join(map(str, spos))))
    f.write(' '.join(map(str, [5]*len(spos))) + '\n')     # self targets on spos
    f.write(' '.join(map(str, [5]*N)) + '\n')             # cross target (all g)
    f.write('%d\n' % len(row1))
    for ms in row1:
        f.write(' '.join(str(cellidx[reps[r]]) for r in ms) + '\n')
print('wrote in_%s.txt' % which)
