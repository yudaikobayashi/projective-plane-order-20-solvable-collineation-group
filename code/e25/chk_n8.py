# independent count of normalised rows 1 for (h, lam) = (2, 2), B = 4  (the shape of PG(2,8))
import itertools
S4 = list(itertools.permutations(range(4)))
def M(s):
    A = [[0]*4 for _ in range(4)]
    for i in range(4):
        A[i][s[i]] += 1   # k=1: s(1)(i) = i'   (s(0) = id)
        A[s[i]][i] += 1   # k=0: i = s(1)(i')
    return tuple(map(tuple, A))
Ms = [M(s) for s in S4]
cnt = 0
for q in itertools.product(range(24), repeat=4):
    ok = True
    for i in range(4):
        for j in range(4):
            if sum(Ms[x][i][j] for x in q) != 2: ok = False; break
        if not ok: break
    cnt += ok
print("normalised rows 1 (n=8 shape):", cnt)
