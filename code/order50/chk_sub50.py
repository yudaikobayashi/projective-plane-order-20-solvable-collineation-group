# chk_sub50.py -- cross-check with the quarter arrays of theory_2026-12-23/sub50u (Z5xZ10: x = e*25 + a*5 + b, U = <a>, W = U x <z>).
# For each quarter array (2 rows x 8 columns over H): can the columns be paired so that, in each pair and for both rows,
# the union of the two cells is a transversal of U' x <z> for one subgroup U' of order 5 of P (condition (ii))?
import sys, itertools
def dec(x): return (x // 25, (x % 25) // 5, x % 5)     # e, a (U-coordinate lam), b (v)
subs = [("U", lambda a, b: b)] + [("V%d" % c, (lambda c: (lambda a, b: (a + c * b) % 5))(c)) for c in range(5)]
def pairings(cols):
    if not cols: yield []; return
    a = cols[0]
    for i in range(1, len(cols)):
        b = cols[i]; rest = cols[1:i] + cols[i + 1:]
        for p in pairings(rest): yield [(a, b)] + p
fn = sys.argv[1]
n = 0; good = 0; hist = {}
for line in open(fn):
    if not line.startswith("Q"): continue
    n += 1
    cols = line.strip().split("|")[1:]
    D = [[], []]
    for c in cols:
        p = c.split("/")
        D[0].append([dec(int(x)) for x in p[0].split()]); D[1].append([dec(int(x)) for x in p[1].split()])
    okpair = {}
    for i in range(8):
        for j in range(i + 1, 8):
            names = []
            for name, inv in subs:
                ok = True
                for r in range(2):
                    els = D[r][i] + D[r][j]
                    if len(els) != 5 or len({inv(a, b) for (e, a, b) in els}) != 5: ok = False; break
                if ok: names.append(name)
            if names: okpair[(i, j)] = names
    found = set()
    for p in pairings(list(range(8))):
        if all(q in okpair for q in p):
            for ch in itertools.product(*[okpair[q] for q in p]): found.add(tuple(sorted(ch)))
    if found: good += 1
    for f in found: hist[f] = hist.get(f, 0) + 1
print(fn, "quarter arrays", n, "with a pairing satisfying (ii):", good)
for k in sorted(hist): print("  ", k, hist[k])
