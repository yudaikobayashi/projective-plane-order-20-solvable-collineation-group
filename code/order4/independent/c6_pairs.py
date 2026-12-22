# notes/order4.md §6 check, part 2: read the D20 partitions, report size types and orbit count under
# left shifts x Aut(D20), and test every ordered pair x every bijection of parts for
# sum_j D_1j^{-1} D_2j = 4Q - 4 (numpy, vectorised over the 120 bijections).
import itertools, collections, numpy as np, psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
from grp import D20, automorphisms, check_group
N, tab, inv, idx = D20()
check_group(N, tab)
# map element (a,b) -> c6b index a + 10 b
el = sorted(idx, key=lambda e: idx[e])
toc = [e[0] + 10*e[1] for e in el]          # python index -> c6b index
fromc = {c: i for i, c in enumerate(toc)}
parts = []
for line in open('d20_partitions.txt'):
    labs = list(map(int, line.split()))
    parts.append(tuple(labs[toc[i]] for i in range(N)))  # label of python element i
P = len(parts)
print('partitions', P)
# verify equation directly
for p in parts:
    v = [0]*N
    for x in range(N):
        for y in range(N):
            if p[x] == p[y]: v[tab[inv[x]][y]] += 1
    assert v[0] == 20 and all(v[g] == 4 for g in range(1, N)), v
print('all satisfy sum D^-1 D = 16 + 4Q')
print('size types', collections.Counter(tuple(sorted(collections.Counter(p).values(), reverse=True)) for p in parts))
# orbits under left shifts and Aut (and right shifts)
auts = automorphisms(N, tab); print('|Aut(D20)|', len(auts))
def key(p):
    blocks = collections.defaultdict(list)
    for x in range(N): blocks[p[x]].append(x)
    return frozenset(frozenset(b) for b in blocks.values())
S = set(key(p) for p in parts); assert len(S) == P
orbs = 0; seen = set(); reps = []
for k0 in S:
    if k0 in seen: continue
    orbs += 1; stack = [k0]; seen.add(k0); reps.append(k0)
    while stack:
        k = stack.pop()
        for q in range(N):
            for phi in auts:
                for side in (0, 1):
                    k2 = frozenset(frozenset((tab[q][phi[x]] if side == 0 else tab[phi[x]][q]) for x in b) for b in k)
                    if k2 not in seen:
                        assert k2 in S; seen.add(k2); stack.append(k2)
print('orbits under left/right shifts and Aut:', orbs)
# compatibility
A = np.array(parts)                        # P x N labels
perms = np.array(list(itertools.permutations(range(5))))   # 120 x 5
R = np.array([[tab[x][g] for x in range(N)] for g in range(N)])  # R[g][x] = x g
good = 0; disjoint = 0
keyidx = {key(p): i for i, p in enumerate(parts)}
row1 = [keyidx[k] for k in reps]
print('row-1 reps', row1)
for i in row1:
    s = perms[:, A[i]]                     # 120 x N : sigma(lab1(x))
    for g in range(N):
        pass
    # for all j at once: M[j, sigma, g] = #{x : s[sigma,x] == A[j, x g]}
    B = A[:, R]                            # P x N(g) x N(x) : lab2(x g)
    eq = (s[None, :, None, :] == B[:, None, :, :]).sum(axis=3)   # P x 120 x N
    disjoint += int((eq[:, :, 0] == 0).sum())
    ok = (eq[:, :, 0] == 0) & (eq[:, :, 1:] == 4).all(axis=2)
    good += int(ok.sum())
print('ordered (row1,row2,bijection) with all columns disjoint:', disjoint)
print('compatible (sum D1j^-1 D2j = 4Q-4):', good)
