# Close the reduced D20 partition list (c6e) under left shifts and Aut(D20); write full list.
import collections, psutil
psutil.Process().nice(psutil.IDLE_PRIORITY_CLASS)
N = 20
def el(a, b): return (a % 10) + 10*b
mul = [[0]*N for _ in range(N)]
for a in range(10):
    for b in range(2):
        for c in range(10):
            for d in range(2):
                s = c if b == 0 else -c
                mul[el(a, b)][el(c, d)] = el(a+s, (b+d) % 2)
auts = []
for u in (1, 3, 7, 9):
    for v in range(10):
        phi = [0]*N
        for a in range(10):
            phi[el(a, 0)] = el(u*a, 0); phi[el(a, 1)] = el(u*a+v, 1)
        auts.append(phi)
def key(lab):
    bl = collections.defaultdict(set)
    for x in range(N): bl[lab[x]].add(x)
    return frozenset(frozenset(b) for b in bl.values())
red = [key(list(map(int, l.split()))) for l in open('d20_partitions_reduced.txt')]
full = set()
for k in red:
    for q in range(N):
        for phi in auts:
            full.add(frozenset(frozenset(mul[q][phi[x]] for x in b) for b in k))
print('reduced', len(red), 'closure under left shifts x Aut:', len(full))
with open('d20_partitions.txt', 'w') as f:
    for k in sorted(full, key=lambda k: sorted(sorted(b) for b in k)):
        lab = [0]*N
        for i, b in enumerate(sorted(k, key=min)):
            for x in b: lab[x] = i
        f.write(' '.join(map(str, lab)) + '\n')
