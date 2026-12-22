r"""
Independent SAT model for a collineation group F = <tau> x| <kappa> (tau order p, kappa order p-1,
kappa tau kappa^-1 = tau^g, g primitive mod p) of a projective plane of order n with n+1 = 3p.

Coordinates (derived by hand, see SUMMARY.md):
  P, L       : the antiflag fixed by tau.
  c          : centre of the elation t = kappa^((p-1)/2), c on L; axis a = Pc.
  psi        : kappa^2, Fano type (order q=(p-1)/2), Fano subplane F contains P, c, d, e (d,e on L).
  P-lines    : A_k = tau^k(a) (k=0..p-1), D_k = tau^k(Pd), E_k = tau^k(Pe).
  labels     : point on A_k with label u = tau^k(alpha_u), alpha_u in a \ {P,c}  (u = 0..n-2, alpha_0 = A0 fixed by kappa)
               point on D_k with label u = tau^k(beta_u),  beta_u in Pd \ {P,d} (beta_0 = B fixed by psi)
               point on E_k with label u = tau^k(t beta_u)
  rows       : the n-1 lines through c other than L, a; row v = the line through c and beta_v (on D_0).
  columns    : the n P-lines other than A_0.
  x[v][col][u] : row v meets column col in the point with label u.

Actions:  tau: (X_k,u) -> (X_{k+1},u);  t: (A_k,u)->(A_{-k},u), (D_k,u)->(E_{-k},u), (E_k,u)->(D_{-k},u)
          psi: (A_k,u)->(A_{hk},pi(u)), (D_k,u)->(D_{hk},sg(u)), (E_k,u)->(E_{hk},sg(u)),  h = g^2.
t fixes every row; psi maps row v to row sg(v).
"""
from itertools import combinations


class Model:
    def __init__(self, n, p, g):
        assert n + 1 == 3 * p
        self.n, self.p, self.g = n, p, g
        self.q = (p - 1) // 2
        self.h = g * g % p
        self.N = n - 1                      # labels and rows
        q = self.q
        assert (n - 2) % q == 0
        # pi = sg : 0 fixed, cycles (1+q i, ..., q+q i)
        self.pi = [0] + [1 + q * ((u - 1) // q) + ((u - 1) % q + 1) % q for u in range(1, self.N)]
        self.sg = list(self.pi)
        self.cols = [('A', k) for k in range(1, p)] + [('D', k) for k in range(p)] + [('E', k) for k in range(p)]
        self.ci = {c: i for i, c in enumerate(self.cols)}
        self.nv = 0
        self.x = [[[self.new() for u in range(self.N)] for c in self.cols] for v in range(self.N)]
        self.cl = []
        # row representatives under psi (row v -> sg(v))
        self.reps = [0] + [1 + q * i for i in range((self.N - 1) // q)]

    def new(self):
        self.nv += 1
        return self.nv

    def X(self, v, col, u):
        return self.x[v][self.ci[col]][u]

    def amo(self, lits):
        # sequential counter
        if len(lits) <= 4:
            for a, b in combinations(lits, 2):
                self.cl.append([-a, -b])
            return
        s = [self.new() for _ in lits[:-1]]
        self.cl.append([-lits[0], s[0]])
        for i in range(1, len(lits) - 1):
            self.cl.append([-lits[i], s[i]])
            self.cl.append([-s[i - 1], s[i]])
            self.cl.append([-lits[i], -s[i - 1]])
        self.cl.append([-lits[-1], -s[-1]])

    def eo(self, lits):
        self.cl.append(list(lits))
        self.amo(lits)

    def eqcell(self, v, c1, w, c2, perm=None):
        """cell (v,c1) == perm(cell (w,c2))"""
        for u in range(self.N):
            a = self.X(v, c1, perm[u] if perm else u)
            b = self.X(w, c2, u)
            self.cl.append([-a, b]); self.cl.append([a, -b])

    def build(self, ks=None, reps=None):
        n, p, N = self.n, self.p, self.N
        # (1) one label per cell
        for v in range(N):
            for c in self.cols:
                self.eo([self.X(v, c, u) for u in range(N)])
        # (2) each column is a permutation of the labels
        for c in self.cols:
            for u in range(N):
                self.eo([self.X(v, c, u) for v in range(N)])
        # row normalisation: row v contains beta_v on D_0
        for v in range(N):
            self.cl.append([self.X(v, ('D', 0), v)])
        # (3) t fixes every row
        for v in range(N):
            for k in range(1, p):
                if k < p - k:
                    self.eqcell(v, ('A', p - k), v, ('A', k))
            for k in range(p):
                self.eqcell(v, ('E', (-k) % p), v, ('D', k))
        # (4) psi maps row v to row sg(v)
        for v in range(N):
            w = self.sg[v]
            for (X, k) in self.cols:
                perm = self.pi if X == 'A' else self.sg
                self.eqcell(w, (X, self.h * k % p), v, (X, k), perm)
        # (5) row r (rep) and tau^k(row w) meet in exactly one point, k = 1..p-1
        ks = ks if ks is not None else range(1, p)
        reps = reps if reps is not None else self.reps
        for r in reps:
            for w in range(N):
                for k in ks:
                    es = []
                    for (X, i) in self.cols:
                        j = (i - k) % p
                        if X == 'A' and (j == 0 or i == 0):
                            continue
                        e = self.new(); es.append(e)
                        for u in range(N):
                            a = self.X(r, (X, i), u); b = self.X(w, (X, j), u)
                            self.cl.append([-a, -b, e])
                            self.cl.append([-e, -a, b])
                    self.eo(es)
        return self

    def decode(self, model):
        s = set(l for l in model if l > 0)
        arr = [[None] * len(self.cols) for _ in range(self.N)]
        for v in range(self.N):
            for ci in range(len(self.cols)):
                for u in range(self.N):
                    if self.x[v][ci][u] in s:
                        arr[v][ci] = u
        return arr


def check_array(M, arr):
    """Direct check of conditions (1)-(5) on an array arr[v][ci] (independent of the CNF)."""
    n, p, N, cols, ci = M.n, M.p, M.N, M.cols, M.ci
    bad = []
    for v in range(N):
        if arr[v][ci[('D', 0)]] != v: bad.append(('norm', v))
    for c in cols:
        if sorted(arr[v][ci[c]] for v in range(N)) != list(range(N)): bad.append(('perm', c))
    for v in range(N):
        for k in range(1, p):
            if arr[v][ci[('A', k)]] != arr[v][ci[('A', p - k)]]: bad.append(('tA', v, k))
        for k in range(p):
            if arr[v][ci[('E', (-k) % p)]] != arr[v][ci[('D', k)]]: bad.append(('tD', v, k))
    for v in range(N):
        w = M.sg[v]
        for (X, k) in cols:
            perm = M.pi if X == 'A' else M.sg
            if arr[w][ci[(X, M.h * k % p)]] != perm[arr[v][ci[(X, k)]]]: bad.append(('psi', v, X, k))
    for r in range(N):
        for w in range(N):
            for k in range(1, p):
                cnt = 0
                for (X, i) in cols:
                    j = (i - k) % p
                    if X == 'A' and (j == 0 or i == 0): continue
                    if arr[r][ci[(X, i)]] == arr[w][ci[(X, j)]]: cnt += 1
                if cnt != 1: bad.append(('meet', r, w, k, cnt))
    return bad
