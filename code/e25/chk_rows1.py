# independent count of normalised rows 1 (s_b(0) = id, B = 4 ordered blocks) for small h,
# from the definition, with ALL shifts u = 1..h-1 (std1.cpp uses u <= h/2 only).
import itertools, sys
from collections import Counter
h, lam = int(sys.argv[1]), int(sys.argv[2])
S4 = list(itertools.permutations(range(4)))
def key(s):   # s: tuple of h perms, s[0] = id
    out = []
    for u in range(1, h):
        A = [0]*16
        for k in range(h):
            p, q = s[k], s[(k-u) % h]
            for i in range(4):
                for i2 in range(4):
                    if p[i] == q[i2]: A[4*i+i2] += 1
        out += A
    return tuple(out)
cnt = Counter()
idp = tuple(range(4))
for rest in itertools.product(S4, repeat=h-1):
    k = key((idp,)+rest)
    if max(k) <= lam: cnt[k] += 1
print("block keys:", len(cnt))
pair = Counter()
ks = list(cnt.items())
for k1, m1 in ks:
    for k2, m2 in ks:
        s = tuple(a+b for a, b in zip(k1, k2))
        if max(s) <= lam: pair[s] += m1*m2
tot = 0
for s, m in pair.items():
    t = tuple(lam - a for a in s)
    tot += m * pair.get(t, 0)
print("normalised rows 1 for h=%d lam=%d:" % (h, lam), tot)
