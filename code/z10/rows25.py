"""Z10xZ10 model: 4x4 array of 5-subsets of Q = Z5^2.

Row i has subgroup U_i (order 5); each cell D_ij is a transversal of U_i in Q;
row condition: sum_j (D_ij^{-1} D_ij) = 20*1 + 4*(Q - U_i).
This script: enumerate "normalized rows" (f_j(0)=0) for one U and count them.
"""
import sys
from itertools import product
from collections import defaultdict

# Q = Z5^2, element index 5a+b.  U = {(0,b)} = {0,1,2,3,4}: cosets indexed by a.
# transversal <-> f: Z5 -> Z5, element (a, f(a)).
# differences: (a-a', f(a)-f(a')) ; only a != a' give elements outside U.
# row condition: for each w != 0 and each u: #{(j,v): f_j(v+w)-f_j(v) = u} = 4.

def profile(f):
    """for w=1,2: tuple of counts over u of f(v+w)-f(v)."""
    out = []
    for w in (1, 2):
        c = [0]*5
        for v in range(5):
            c[(f[(v+w) % 5] - f[v]) % 5] += 1
        out.extend(c)
    return tuple(out)

funcs = [f for f in product(range(5), repeat=5) if f[0] == 0]   # 625 normalized
print("normalized transversals:", len(funcs))

prof = [profile(f) for f in funcs]

# pairs
pairs = defaultdict(list)
for i in range(len(funcs)):
    pi = prof[i]
    for j in range(len(funcs)):
        pj = prof[j]
        key = tuple(x+y for x, y in zip(pi, pj))
        pairs[key].append((i, j))
print("pair profiles:", len(pairs))

target = (4,)*10
rows = []
for key, lst in pairs.items():
    comp = tuple(t - k for t, k in zip(target, key))
    if min(comp) < 0:
        continue
    if comp in pairs:
        for (a, b) in lst:
            for (c, d) in pairs[comp]:
                rows.append((a, b, c, d))
print("normalized rows (ordered 4-tuples):", len(rows))

# how many up to column permutation / as sets of 4 functions
uniq = set(tuple(sorted(r)) for r in rows)
print("up to column permutation:", len(uniq))

# sample
for r in rows[:5]:
    print([funcs[k] for k in r])
