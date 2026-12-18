"""Build the projective plane from a SOL line of zcheck and check it is a plane of order n.
usage: python verify.py N B T solfile
Points: P, R_(j,s) on L, (x,(i,t),a) = psi^a x_(i,t).  Lines: L, l_(i,t) through P, m_(j,s),b = psi^b m_(j,s).
psi^a x_(i,t) on psi^b m_(j,s)  iff  a = W[(i,t)][(j,s)] + b.
"""
import sys, itertools

def build(N, B, T, phi):
    n = N + 1
    rows = [(i, t) for i in range(B) for t in range(T)]
    def W(r, c):
        (i, t), (j, s) = r, c
        if (i, t) == (j, s):
            return None
        return phi[(i * B + j) * T + (s - t) % T]
    pts = ['P'] + [('R', c) for c in rows] + [('x', r, a) for r in rows for a in range(N)]
    idx = {p: k for k, p in enumerate(pts)}
    lines = []
    lines.append([idx[('R', c)] for c in rows])                     # L
    for r in rows:                                                     # lines through P
        lines.append([idx['P'], idx[('R', r)]] + [idx[('x', r, a)] for a in range(N)])
    for c in rows:
        for b in range(N):
            L = [idx[('R', c)]]
            for r in rows:
                w = W(r, c)
                if w is not None:
                    L.append(idx[('x', r, (w + b) % N)])
            lines.append(L)
    return n, pts, lines

def check(n, pts, lines):
    v = n * n + n + 1
    if len(pts) != v or len(lines) != v:
        return False, 'counts'
    if any(len(set(L)) != n + 1 for L in lines):
        return False, 'line size'
    sets = [set(L) for L in lines]
    for a, b in itertools.combinations(range(v), 2):
        if len(sets[a] & sets[b]) != 1:
            return False, f'lines {a},{b} meet in {len(sets[a] & sets[b])}'
    return True, 'ok'

if __name__ == '__main__':
    N, B, T = map(int, sys.argv[1:4])
    ok_all, cnt = True, 0
    for line in open(sys.argv[4]):
        if not line.startswith('SOL'):
            continue
        vals = list(map(int, line.split()[1:]))
        n, pts, lines = build(N, B, T, vals)
        ok, msg = check(n, pts, lines)
        cnt += 1
        if not ok:
            ok_all = False
            print('FAIL', msg, line.strip())
    print(f'verified {cnt} solutions, all planes: {ok_all}')
