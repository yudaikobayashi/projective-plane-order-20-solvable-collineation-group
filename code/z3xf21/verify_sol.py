# Rebuild the incidence structure from a zsemi SOL line and check the projective plane axioms directly.
# Points: P0, (g, inf) for g in Z_N (on L0), (g, i) for orbit i.  Lines: L0, P0-lines m_g, lines (j, h).
# (j, h) contains (h, inf) and (g, phi_i(g - h)) ... i.e. point (g, i) with phi_i(g - h) = j.
import sys, itertools

def check(N, rows):
    R = N - 2
    pts = ['P0'] + [('inf', g) for g in range(N)] + [(i, g) for i in range(R) for g in range(N)]
    pid = {p: k for k, p in enumerate(pts)}
    lines = []
    lines.append([pid[('inf', g)] for g in range(N)])                       # L0
    for g in range(N):
        lines.append([pid['P0'], pid[('inf', g)]] + [pid[(i, g)] for i in range(R)])
    for j in range(R):
        for h in range(N):
            L = [pid[('inf', h)]]
            for i in range(R):
                for x in range(1, N):
                    if rows[i][x - 1] == j:
                        L.append(pid[(i, (x + h) % N)])
            lines.append(L)
    n = N - 1
    v = n * n + n + 1
    assert len(pts) == v and len(lines) == v, (len(pts), len(lines))
    for L in lines:
        if len(L) != n + 1 or len(set(L)) != n + 1:
            return 'bad line size %d' % len(L)
    cover = {}
    for k, L in enumerate(lines):
        for a, b in itertools.combinations(sorted(L), 2):
            if (a, b) in cover:
                return 'pair on two lines'
            cover[(a, b)] = k
    if len(cover) != v * (v - 1) // 2:
        return 'not all pairs covered'
    # group check: translation g -> g+1 maps lines to lines
    S = set(frozenset(L) for L in lines)
    def tr(p):
        q = pts[p]
        if q == 'P0': return p
        return pid[(q[0], (q[1] + 1) % N)]
    for L in lines:
        if frozenset(tr(p) for p in L) not in S:
            return 'Z_N not a collineation'
    if PSI:
        m, f = PSI
        pi = list(range(f)) + [0]*(R-f)
        for a in range(f, R, 3):
            pi[a], pi[a+1], pi[a+2] = a+1, a+2, a
        def ps(p):
            q = pts[p]
            if q == 'P0': return p
            if q[0] == 'inf': return pid[('inf', (m*q[1]) % N)]
            return pid[(pi[q[0]], (m*q[1]) % N)]
        for L in lines:
            if frozenset(ps(p) for p in L) not in S:
                return 'psi not a collineation'
        fixed = sum(1 for p in range(v) if ps(p) == p)
        return 'OK plane of order %d, Z_N and psi collineations, psi fixes %d points' % (n, fixed)
    return 'OK plane of order %d' % n

PSI = None
if __name__ == '__main__':
    N = int(sys.argv[1])
    if len(sys.argv) > 3: PSI = (int(sys.argv[3]), int(sys.argv[4]))
    for line in open(sys.argv[2]):
        if not line.startswith('SOL'):
            continue
        parts = line.split('|')[1:]
        rows = [list(map(int, p.split())) for p in parts]
        print(check(N, rows))
