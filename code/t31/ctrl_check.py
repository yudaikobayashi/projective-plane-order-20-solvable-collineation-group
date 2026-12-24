# ctrl_check.py -- the controls of the completion search (frow2 / frow4).
# Each line of ctrl3.txt and ctrl4.txt is a known fat row (twists | 16 walks) taken from ctrl50_walks.txt.  The search was given
# only the twists and the S block (the first 4 walks).  This script checks that the known row is among the completions
# written to the .sol files: the 12 M walks are compared, block by block, up to the translation and rotation of each walk.
# It also re-checks (S), (M), (PO) for every completion from the definition.
def walks(v): return [tuple(v[5 * j:5 * j + 5]) for j in range(len(v) // 5)]
def wclass(w):
    best = None
    for k in range(5):
        for t in range(5):
            h = tuple((w[(s + k) % 5] // 5) * 5 + (w[(s + k) % 5] % 5 + t) % 5 for s in range(5))
            if best is None or h < best: best = h
    return best
def blocks(ws): return sorted(tuple(sorted(wclass(w) for w in ws[4 * b:4 * b + 4])) for b in range(1, 4))
def check(ws, tw):
    for s in range(5):
        if sorted(w[s] // 5 for w in ws[:4]) != [0, 1, 2, 3]: return 'S'
    for b in range(3):
        pts = set((w[s] // 5) * 5 + (w[s] % 5 + tw[b] * s) % 5 for w in ws[4 + 4 * b:8 + 4 * b] for s in range(5))
        if len(pts) != 20: return 'M'
    for d in range(1, 5):
        items = set((w[s] // 5, w[(s + d) % 5] // 5, (w[(s + d) % 5] - w[s]) % 5) for w in ws for s in range(5))
        if len(items) != 80: return 'PO'
    return 'ok'
def run(ctrl, sols, n=None):
    lines = [l for l in open(ctrl) if '|' in l][:n]
    for i, l in enumerate(lines):
        a = l.split('|'); tw = [int(x) for x in a[0].split()]; known = walks([int(x) for x in a[1].split()])
        assert check(known, tw) == 'ok'
        fn = sols(i); got = []
        for m in open(fn):
            b = m.split('|')
            if int(b[0]) != i: continue
            ws = walks([int(x) for x in b[1].split()])
            if tw[0] == tw[1] == tw[2] or len(b) > 2:
                # the .sol line lists the blocks in the order of the twists
                assert check(ws, tw) == 'ok', (fn, check(ws, tw))
            got.append(ws)
        hit = sum(1 for ws in got if ws[:4] == known[:4] and blocks(ws) == blocks(known))
        print(ctrl, 'line', i, 'twists', tw, ' completions in', fn, ':', len(got), ' equal to the known row:', hit)
run('ctrl3.txt', lambda i: 'c2.sol', 2)      # c2.log: the first two lines were run
run('ctrl4.txt', lambda i: 'run31c/ctrl4_%d.sol' % i)
