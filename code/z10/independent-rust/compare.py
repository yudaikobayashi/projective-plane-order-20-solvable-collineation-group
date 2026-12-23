import re, sys, os
d = os.path.dirname(os.path.abspath(__file__))
old = {}
cur = None
for line in open(os.path.join(d, '..', 'all_results.log'), encoding='utf-8', errors='replace'):
    m = re.match(r'=== CLASS (\d+)', line)
    if m:
        cur = int(m.group(1)); old.setdefault(cur, {})
    m = re.match(r'candidates: (\d+)', line)
    if m and cur: old[cur]['c'] = int(m.group(1))
    m = re.match(r'compatible candidate pairs: (\d+)', line)
    if m and cur: old[cur]['p'] = int(m.group(1))
new = {}
for line in open(os.path.join(d, 'results.tsv')):
    w = line.rstrip('\n').split('\t')
    new[int(w[0])] = w
ok = bad = 0
for c in sorted(set(old) | set(new)):
    o = old.get(c, {}); n = new.get(c)
    if n is None or 'c' not in o:
        print('MISSING', c, o, n); bad += 1; continue
    same = (int(n[3]) == o['c'] and int(n[4]) == o['p'])
    ok += same; bad += (not same)
    if not same or int(n[4]) > 0:
        print(('OK  ' if same else 'DIFF'), c, 'old', o, 'new', n[1:])
print('classes', len(new), 'agree', ok, 'disagree/missing', bad)
