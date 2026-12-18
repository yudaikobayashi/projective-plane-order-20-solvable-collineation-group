import sys, itertools
sys.argv = sys.argv
import pgcheck as P
def write(q):
    K = P.F(q); G = P.find_sl25(K); gi = {g: i for i, g in enumerate(G)}
    mul = [[gi[P.mm(K, g, h)] for h in G] for g in G]
    def norm(v):
        for c in v:
            if c:
                ic = K.inv[c]; return tuple(K.mul(ic, x) for x in v)
    pts = sorted({norm(v) for v in itertools.product(K.els, repeat=3) if any(v)})
    pid = {x: i for i, x in enumerate(pts)}
    def app(A, v):
        return norm((K.add(K.mul(A[0][0], v[0]), K.mul(A[0][1], v[1])), K.add(K.mul(A[1][0], v[0]), K.mul(A[1][1], v[1])), v[2]))
    act = [[pid[app(A, x)] for x in pts] for A in G]
    dot = lambda l, x: K.add(K.add(K.mul(l[0], x[0]), K.mul(l[1], x[1])), K.mul(l[2], x[2]))
    lines = [frozenset(pid[x] for x in pts if dot(l, x) == 0) for l in pts]
    lid = {L: i for i, L in enumerate(lines)}
    seen = set(); orbs = []
    for j, L in enumerate(lines):
        if j in seen: continue
        o = {lid[frozenset(act[g][x] for x in L)] for g in range(120)}; seen |= o
        Kst = [g for g in range(120) if frozenset(act[g][x] for x in L) == L]
        orbs.append(Kst)
    with open(f'in_pg{q}.txt', 'w') as f:
        f.write(f"{q} 120 {len(pts)} {len(orbs)} 0\n")
        for r in mul: f.write(' '.join(map(str, r)) + '\n')
        for r in act: f.write(' '.join(map(str, r)) + '\n')
        for Kst in orbs:
            f.write(f"{len(Kst)} " + ' '.join(map(str, Kst)) + "\n0\n0\n")
for q in map(int, sys.argv[1:]): write(q)
