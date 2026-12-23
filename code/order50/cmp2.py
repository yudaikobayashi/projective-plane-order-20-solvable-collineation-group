# cmp2.py rows-prefix ver2-prefix : compare ver2.py (count, hash of solution set) with the SOL files of row2.cpp
import sys, glob, hashlib, collections
sol = collections.defaultdict(list)
for l in open(sys.argv[1]):
    t = l.split(); 
    if t and t[0] == 'SOL':
        cells = collections.defaultdict(list)
        for e in t[2:]:
            j, r = e.split(':'); h, lam = r.split('.'); cells[int(j)].append((int(h), int(lam)))
        sol[int(t[1])].append(' '.join('%d:%d.%d' % (j, h, lam) for j in range(8) for (h, lam) in sorted(cells[j], key=lambda x: x[0] % 5)))
n = bad = pos = 0
for f in glob.glob(sys.argv[2]):
    for l in open(f):
        ln, cnt, hh = l.split(); ln = int(ln); n += 1
        S = sorted(sol.get(ln, [])); pos += bool(S)
        if len(S) != int(cnt) or hashlib.md5('\n'.join(S).encode()).hexdigest()[:12] != hh: bad += 1; print('MISMATCH', ln)
print('compared', n, 'lines; with solutions', pos, '; mismatches', bad)
