# Completeness check of the row-1 enumeration: the set of normalised rows must be closed under Aut(H)_W.
# Also counts the classes of row 1 under Aut(H)_W x (column translations).
# usage: python autcheck.py <case name, e.g. Z100_W0>
import sys, os, ast
import gen_groups as gg
H = os.path.dirname(os.path.abspath(__file__))
name = sys.argv[1]
grp = name.rsplit('_W', 1)[0]
spec = next(g for g in gg.GROUPS if g[0] == grp)
kind = spec[1]
f = open(os.path.join(H, 'cases', name + '.txt')).read().split()
N = int(f[0]); tab = [[int(f[2 + i * N + j]) for j in range(N)] for i in range(N)]
W = set(int(x) for x in f[2 + N * N:])
mul = gg.build(kind, spec[2])
assert mul == tab
inv = [next(y for y in range(N) if tab[x][y] == 0) for x in range(N)]
auts = [a for a in gg.automorphisms(tab, kind) if set(a[x] for x in W) == W]
def canon(B):
    return min(tuple(sorted(tab[inv[x]][y] for y in B)) for x in B)
rows = set()
for line in open(os.path.join(H, 'rowsdump', name + '.rows')):
    r = ast.literal_eval(line.strip())
    rows.add(tuple(tuple(b) for b in r))
for r in rows:
    for b in r:
        assert tuple(b) == canon(b)
closed = True
seen = set(); classes = 0
for r in sorted(rows):
    if r in seen: continue
    classes += 1
    orb = set()
    for a in auts:
        img = tuple(canon([a[x] for x in b]) for b in r)
        if img not in rows:
            closed = False
        orb.add(img)
    seen |= orb
print(f"{name}: rows {len(rows)}, |Aut_W| = {len(auts)}, closed under Aut_W: {closed}, classes {classes}")
