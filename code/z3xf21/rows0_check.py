# Independent enumeration of the possible row 0 for Z3 x F21 (LOG.md section 3): x4-invariant difference partitions
# of Z21\{0} with exactly one invariant block B0, {7,14} subset of B0; counted up to multipliers (Z21^*).
# Compare with zpsi (32 classes, row0_21.txt).
import itertools
N, m = 21, 4
els = list(range(1, N))
cyc = []
seen = set()
for x in els:
    if x in seen: continue
    o = []; y = x
    while y not in o:
        o.append(y); y = y * m % N
    seen |= set(o); cyc.append(tuple(o))
fixed = [c for c in cyc if len(c) == 1]
three = [c for c in cyc if len(c) == 3]

def diffs_ok(blocks):
    used = set()
    for B in blocks:
        for a in B:
            for b in B:
                if a != b:
                    d = (a - b) % N
                    if d in used: return False
                    used.add(d)
    return len(used) == N - 1

def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for p in set_partitions(rest):
        yield [[first]] + p
        for k in range(len(p)):
            yield p[:k] + [[first] + p[k]] + p[k + 1:]

parts = set()
for r in range(len(three) + 1):
    for inB0 in itertools.combinations(three, r):
        B0 = frozenset([7, 14] + [x for c in inB0 for x in c])
        rest = [c for c in three if c not in inB0]
        for grouping in set_partitions(rest):
            # each group of cycles gives a block orbit {B, 4B, 16B}; B has one element of each cycle
            choices = []
            for grp in grouping:
                opts = []
                for rot in itertools.product(range(3), repeat=len(grp) - 1):
                    B = [grp[0][0]] + [grp[t + 1][rot[t]] for t in range(len(grp) - 1)]
                    opts.append(B)
                choices.append(opts)
            for pick in itertools.product(*choices):
                blocks = [B0]
                for B in pick:
                    for s in range(3):
                        blocks.append(frozenset(b * pow(m, s, N) % N for b in B))
                if len(blocks) <= N - 2 and diffs_ok(blocks):
                    parts.add(frozenset(blocks))
# singletons: a block may be a single element; the scheme above covers them (group of one cycle -> 3 singletons)
print('x4-invariant difference partitions with one invariant block containing {7,14}:', len(parts))
units = [a for a in range(1, N) if all(a % p for p in (3, 7))]
def key(P):
    return tuple(sorted(tuple(sorted(B)) for B in P))
classes = set()
for P in parts:
    imgs = [frozenset(frozenset(a * x % N for x in B) for B in P) for a in units]
    imgs = [Q for Q in imgs if Q in parts]
    classes.add(min(key(Q) for Q in imgs))
print('classes under multipliers:', len(classes))
# compare with zpsi's row0_21.txt
z = set()
for line in open('row0_21.txt'):
    if not line.startswith('ROW0'): continue
    lab = list(map(int, line.split()[2:]))
    bl = {}
    for x, j in zip(range(1, N), lab): bl.setdefault(j, []).append(x)
    P = frozenset(frozenset(B) for B in bl.values())
    assert P in parts, 'zpsi row 0 not in independent list'
    z.add(key(P))
canon_z = set()
for k in z:
    P = frozenset(frozenset(B) for B in k)
    canon_z.add(min(key(frozenset(frozenset(a * x % N for x in B) for B in P)) for a in units))
print('zpsi row0 classes:', len(z), 'distinct up to multipliers:', len(canon_z), 'same set as independent:', canon_z == classes)
