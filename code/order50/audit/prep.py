# prep.py -- convert the pairs of program 1 (rows1_*.txt + row2_*_all.sol) and of program 2 (*.pairs) to one format
# (16 hex masks, bit = lam + 5 v + 25 e), all in the block order / subgroups of program 2's configuration.
import sys, os, collections
# Usage: python prep.py <dir of program 1: rows1_a1.txt, rows1_a22.txt, row2_a1_all.sol, row2_a22_all.sol> <dir independent/out>
T = sys.argv[1].rstrip("/") + "/"
R = sys.argv[2].rstrip("/") + "/"
def idx(l, v, e): return l % 5 + 5 * (v % 5) + 25 * (e % 2)
def el(h, lam): return idx(lam, h % 5, h % 2)
def parse_row1(line):
    p = line.rstrip("\n").split("|")
    name = p[0].split()[1]; cc = list(map(int, p[1].split()))
    cells = [[el(*map(int, t.split("."))) for t in c.split()] for c in p[2].split(";")]
    return name, cc, cells
def load_p1(rows1, sol):
    rows = open(T + rows1).read().splitlines()
    out = collections.defaultdict(list)
    for l in open(T + sol):
        t = l.split()
        if not t or t[0] != "SOL": continue
        name, cc, c1 = parse_row1(rows[int(t[1]) - 1])
        c2 = [[] for _ in range(8)]
        for tok in t[2:]:
            j, r = tok.split(":"); h, lam = map(int, r.split(".")); c2[int(j)].append(el(h, lam))
        out[name].append((cc, c1, c2))
    return out
def transform(cc, c1, c2, target):
    """bring to the block sequence `target` (list of 4 c's, -1 = U) by an automorphism (lam,v)->(a lam + b v, d v) and a block permutation"""
    src = [cc[2 * b] for b in range(4)]
    for a in range(1, 5):
        for d in range(1, 5):
            for b in range(5):
                f = lambda c: c if c < 0 else ((a * c - b) * pow(d, -1, 5)) % 5
                img = [f(c) for c in src]
                if sorted(img) == sorted(target):
                    perm = []; used = set()
                    for c in img:
                        k = next(k for k in range(4) if target[k] == c and k not in used); used.add(k); perm.append(k)
                    phi = lambda x: idx(a * (x % 5) + b * ((x // 5) % 5), d * ((x // 5) % 5), x // 25)
                    n1 = [None] * 8; n2 = [None] * 8
                    for bl in range(4):
                        for be in range(2):
                            n1[2 * perm[bl] + be] = [phi(x) for x in c1[2 * bl + be]]
                            n2[2 * perm[bl] + be] = [phi(x) for x in c2[2 * bl + be]]
                    return n1, n2
    raise ValueError
mask = lambda c: "%x" % sum(1 << x for x in c)
def write(fn, target, pairs):
    with open(fn, "w") as f:
        f.write(" ".join(map(str, target)) + "\n")
        for c1, c2 in pairs: f.write(" ".join(map(mask, c1 + c2)) + "\n")
    print(fn, len(pairs))
TYPES = {"t211_a1": ([-1, 0, 0, 1], "(2,1,1)"), "t1111_a1": ([-1, 0, 1, 2], "(1,1,1,1)"), "t22_a2": ([-1, -1, 0, 0], "(2,2)")}
p1a = load_p1("rows1_a1.txt", "row2_a1_all.sol"); p1b = load_p1("rows1_a22.txt", "row2_a22_all.sol")
print({k: len(v) for k, v in p1a.items()}, {k: len(v) for k, v in p1b.items()})
for t, (target, pref) in TYPES.items():
    src = p1b if t == "t22_a2" else p1a
    pairs = [transform(cc, c1, c2, target) for name, lst in src.items() if name.startswith(pref) for (cc, c1, c2) in lst]
    write("p1_%s.in" % t, target, pairs)
    with open("p2_%s.in" % t, "w") as f:
        f.write(" ".join(map(str, target)) + "\n"); n = 0
        for l in open(R + t + ".pairs"):
            a, b = l.split(";")[1].split("|"); f.write(a.strip() + " " + b.strip() + "\n"); n += 1
    print("p2_%s.in" % t, n)
