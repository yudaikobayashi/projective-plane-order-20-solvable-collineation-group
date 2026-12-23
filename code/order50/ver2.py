# ver2.py -- independent check of row2.cpp (different search: column by column, no exact-cover heuristics).
# Usage: python ver2.py rows1.txt line1 line2 ...   (1-based line numbers as in "R"/"SOL")
# Prints for each line the number of rows 2 and a hash of the sorted solution set in the SOL format of row2.cpp.
import sys, itertools, hashlib
def parse(s):
    a, b, c = s.rstrip('\n').split('|')
    cc = [int(x) for x in b.split()]
    row = [[tuple(int(y) for y in t.split('.')) for t in cell.split()] for cell in c.split(';')]
    return cc, row
def colcands(cell, c, j):
    have = {h % 5 for h, l in cell}
    miss = [v for v in range(5) if v not in have]
    out = []
    els = [[(h, l) for h in range(10) if h % 5 == v for l in range(5)] for v in miss]
    for ch in itertools.product(*els):
        cross = 0; ok = True
        for (h2, l2) in ch:
            for (h1, l1) in cell:
                b = 1 << (((h2 - h1) % 10) * 5 + (l2 - l1) % 5)
                if cross & b: ok = False; break
                cross |= b
            if not ok: break
        if not ok: continue
        selfm = 0
        for x, y in itertools.permutations(ch, 2):
            b = 1 << (((x[0] - y[0]) % 10) * 5 + (x[1] - y[1]) % 5)
            if selfm & b: ok = False; break
            selfm |= b
        if not ok: continue
        vm = 0
        if c >= 0:
            for (h, l) in ch:
                b = 1 << ((j // 2) * 5 + (l + c * (h % 5)) % 5)
                if vm & b: ok = False; break
                vm |= b
            if not ok: continue
        out.append((cross | (selfm << 50) | (vm << 100), ch))
    return out
W = sum(1 << (g * 5 + d) for g in (0, 5) for d in range(5))
FULL = ((1 << 50) - 1) ^ W
def solve(cc, row):
    # sanity of row 1 itself
    for b in range(4):
        if cc[2*b] >= 0:
            ks = [(l + cc[2*b] * (h % 5)) % 5 for j in (2*b, 2*b+1) for h, l in row[j]]
            assert sorted(ks) == [0,1,2,3,4], 'row 1 violates (ii)'
        else:
            vs = [h % 5 for j in (2*b, 2*b+1) for h, l in row[j]]
            assert sorted(vs) == [0,1,2,3,4]
    cands = [colcands(row[j], cc[j], j) for j in range(8)]
    order = sorted(range(8), key=lambda j: len(cands[j]))
    res = []
    def rec(k, m, acc):
        if k == 8:
            if m & ((1 << 50) - 1) == FULL: res.append(dict(acc))
            return
        j = order[k]
        for cm, ch in cands[j]:
            if cm & m: continue
            acc.append((j, ch)); rec(k + 1, m | cm, acc); acc.pop()
    rec(0, 0, [])
    return res
lines = open(sys.argv[1]).read().split('\n')
args = sys.argv[2:]
if len(args) == 1 and '-' in args[0]:
    a, b = args[0].split('-'); args = range(int(a), int(b) + 1)   # inclusive range of line numbers
for a in args:
    n = int(a)
    if n > len(lines) or not lines[n - 1].strip(): break
    cc, row = parse(lines[n - 1])
    res = solve(cc, row)
    S = sorted(' '.join('%d:%d.%d' % (j, h, l) for j in range(8) for (h, l) in sorted(r[j], key=lambda x: x[0] % 5)) for r in res)
    print(n, len(res), hashlib.md5('\n'.join(S).encode()).hexdigest()[:12], flush=True)
