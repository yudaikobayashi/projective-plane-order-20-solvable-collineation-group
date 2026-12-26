# hall16.py -- Hall plane of order 16 (derivation of AG(2,16) w.r.t. slopes GF(4) u {inf}) and its 2-group S (order 4096)
#   elements (k,a,s,t): (x,y) -> (x^(2^k) + s, y^(2^k) + a*x^(2^k) + t),  k in Z4, a in GF(4), s,t in GF(16)
import numpy as np, itertools, sys
def gmul(a, b):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a & 16: a ^= 0b10011
    return r
MT = [[gmul(a, b) for b in range(16)] for a in range(16)]
def gpow(a, e):
    r = 1
    for _ in range(e): r = MT[r][a]
    return r
F4 = sorted(x for x in range(16) if gpow(x, 4) == x)
assert len(F4) == 4
FR = [[gpow(x, 2 ** k) for x in range(16)] for k in range(4)]
# lines of the Hall plane (affine parts as sorted tuples of point ids x*16+y) ; infinite point id per line
lines = []; linf = []
nonder = [m for m in range(16) if m not in F4]
for m in nonder:
    for k in range(16):
        lines.append(tuple(sorted(x * 16 + (MT[m][x] ^ k) for x in range(16)))); linf.append(('m', m))
dreps = []
seen = set()
for d in range(1, 16):
    if d in seen: continue
    dreps.append(d); seen |= {MT[d][f] for f in F4 if f}
assert len(dreps) == 5
for d in dreps:
    base = [(MT[d][r], MT[d][s]) for r in F4 for s in F4]
    got = set()
    for u in range(16):
        for v in range(16):
            L = tuple(sorted((x ^ u) * 16 + (y ^ v) for x, y in base))
            if L not in got: got.add(L); lines.append(L); linf.append(('d', d))
assert len(lines) == 272
infpts = sorted(set(linf)); infid = {p: i for i, p in enumerate(infpts)}
LID = {L: i for i, L in enumerate(lines)}
def check_plane():
    cnt = np.zeros((256, 256), dtype=np.int32)
    for L in lines:
        for p in L:
            for q in L: cnt[p, q] += 1
    assert (cnt - 17 * np.eye(256, dtype=np.int32) == 1 - np.eye(256, dtype=np.int32)).all()
    # two lines of the same class are disjoint
    for c in infpts:
        ls = [set(lines[i]) for i in range(272) if linf[i] == c]
        assert len(ls) == 16 and len(set().union(*ls)) == 256
def elem_perm(k, a, s, t):
    return tuple((FR[k][x] ^ s) * 16 + (FR[k][y] ^ MT[a][FR[k][x]] ^ t) for x in range(16) for y in range(16))
def line_img(pp, i):
    return LID[tuple(sorted(pp[p] for p in lines[i]))]
if __name__ == "__main__":
    check_plane(); print("Hall(16): plane axioms OK, 272 affine lines, 17 points at infinity")
