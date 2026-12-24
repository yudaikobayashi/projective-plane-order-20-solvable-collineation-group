# Independent completeness test of the list of rows 1:
# (1) a Python canonical form under the gauge group (relabelling of line classes per block, of point classes, shifts per
#     block, block permutations, k -> r k) gives 50,483 DIFFERENT values on rows1_n20_all.txt;
# (2) every second row of every two-row array (found by a different route, the class-function join) satisfies the
#     self conditions, so its canonical form must be in the list.
import itertools, sys
S4 = list(itertools.permutations(range(4))); sid = {p: i for i, p in enumerate(S4)}
h, B = 5, 4
mul = lambda p, q: tuple(p[q[i]] for i in range(4))
def inv(p):
    r = [0]*4
    for i, j in enumerate(p): r[j] = i
    return tuple(r)
def canon(row):   # row: list of 20 indices
    blocks = [[S4[row[b*h+k]] for k in range(h)] for b in range(B)]
    best = None
    for rho in S4:
        ri = inv(rho)
        for r in range(1, h):
            img = []
            for blk in blocks:
                t = [mul(ri, mul(blk[(r*k) % h], rho)) for k in range(h)]      # k -> r k, point classes relabelled
                cands = []
                for sh in range(h):
                    base = inv(t[sh])                                              # line classes relabelled so that s(0) = id
                    cands.append(tuple(sid[mul(base, t[(k+sh) % h])] for k in range(h)))
                img.append(min(cands))
            img = tuple(sorted(img))
            if best is None or img < best: best = img
    return best
rows = [list(map(int, l.split()))[1:] for l in open("rows1_n20_all.txt")]
C = {}
for i, r in enumerate(rows): C.setdefault(canon(r), []).append(i)
print("rows 1:", len(rows), " distinct Python canonical forms:", len(C))
two = [list(map(int, l.split())) for l in open("r2_all.rows")]
miss = 0; hit = set()
for v in two:
    c = canon(v[21:41])
    if c in C: hit.add(C[c][0])
    else: miss += 1
    c1 = canon(v[1:21]); assert c1 in C
print("second rows tested:", len(two), " not in the list:", miss, " distinct classes hit:", len(hit))
