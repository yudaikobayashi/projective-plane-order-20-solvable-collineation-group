# The P-orbit stage for |G| = 200 (G = P ⋊ S, |P| = 25, |S| = 8), notes/order200.md §3. CP-SAT version (not used for the result; e200b.py counts all solutions).
# G is semiregular on the 400 points off l and the 400 lines not through c (2 orbits each). D_ij = {g : g x_i ∈ L_j}, E_ij = image of D_ij in S = G/P (coefficient sum 10).
#   rows:    Σ_j E_ij^(-1) E_kj = δ_ik (20 - 5 W_i) + 25 S     (W_i = image of the stabiliser of the line c x_i, order 4)
#   columns: Σ_i E_ij E_ij'^(-1) = δ_jj' (20 - 5 W'_j) + 25 S  (W'_j = image of the stabiliser of the point L_j ∩ l, order 4)
# For S = Z8, Z4xZ2, Q8 and all choices of W: is there a solution? (CP-SAT, 2 workers, Idle.) GR (the three groups) is imported by e200b.py.
import itertools, sys, ctypes
try: ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass
def q8mul(x, y):       # element (a, b): i^a j^b, a ∈ Z4, b ∈ Z2, j i = i^-1 j, j^2 = i^2
    a, b = x; c, d = y
    aa = (a + (c if b == 0 else -c)) % 4
    if b == 1 and d == 1: return ((aa + 2) % 4, 0)
    return (aa, (b + d) % 2)
GR = {'Z8': ([(i,) for i in range(8)], lambda x, y: ((x[0] + y[0]) % 8,)),
      'Z4xZ2': ([(a, b) for a in range(4) for b in range(2)], lambda x, y: ((x[0] + y[0]) % 4, (x[1] + y[1]) % 2)),
      'Q8': ([(a, b) for a in range(4) for b in range(2)], q8mul)}
def run(name, limit=3):
    from ortools.sat.python import cp_model     # only needed here; e200b.py imports GR without OR-Tools
    el, mul = GR[name]; n = 8; idx = {e: i for i, e in enumerate(el)}
    M = [[idx[mul(a, b)] for b in el] for a in el]
    e0 = next(i for i in range(n) if all(M[i][j] == j for j in range(n)))
    subs = set()
    for a in range(n):
        for b in range(n):
            H = {e0}; fr = [e0]
            while fr:
                x = fr.pop()
                for g in (a, b):
                    y = M[x][g]
                    if y not in H: H.add(y); fr.append(y)
            if len(H) == 4: subs.add(frozenset(H))
    subs = sorted(subs, key=sorted)
    for W1, W2, V1, V2 in itertools.product(subs, repeat=4):
        if sorted(W1) > sorted(W2) or (W1 == W2 and sorted(V1) > sorted(V2)): continue     # swapping the point orbits / the line orbits
        inv_ = {h for h in range(n) if M[h][h] == e0}
        if MODE == 'main' and not (W1 == W2 and V1 == V2 and inv_ <= W1 and inv_ <= V1): continue   # only the cases left by notes/order200.md §1
        if MODE == 'rest' and (W1 == W2 and V1 == V2 and inv_ <= W1 and inv_ <= V1): continue
        m = cp_model.CpModel()
        E = {(i, j, s): m.NewIntVar(0, 5, f'e{i}{j}{s}') for i in range(2) for j in range(2) for s in range(n)}
        for i in range(2):
            for j in range(2): m.Add(sum(E[i, j, s] for s in range(n)) == 10)
        pr = {}
        def P(a, b):
            k = (a, b) if a <= b else (b, a)
            if k not in pr:
                v = m.NewIntVar(0, 25, ''); m.AddMultiplicationEquality(v, [E[k[0]], E[k[1]]]); pr[k] = v
            return pr[k]
        Ws = [W1, W2]; Vs = [V1, V2]
        for i in range(2):
            for k in range(2):
                for g in range(n):
                    rhs = 25 + ((20 if g == e0 else 0) - (5 if g in Ws[i] else 0) if i == k else 0)
                    m.Add(sum(P((i, j, x), (k, j, M[x][g])) for j in range(2) for x in range(n)) == rhs)
        for j in range(2):
            for k in range(2):
                for g in range(n):
                    rhs = 25 + ((20 if g == e0 else 0) - (5 if g in Vs[j] else 0) if j == k else 0)
                    m.Add(sum(P((i, j, M[g][x]), (i, k, x)) for i in range(2) for x in range(n)) == rhs)
        s = cp_model.CpSolver(); s.parameters.num_workers = 2; s.parameters.max_time_in_seconds = 600
        r = s.Solve(m); st = s.StatusName(r)
        res = {'INFEASIBLE': 'contradiction', 'OPTIMAL': 'solution', 'FEASIBLE': 'solution'}.get(st, 'undecided')
        ex = ''
        if res == 'solution': ex = ' example ' + str([[ [s.Value(E[i, j, x]) for x in range(n)] for j in range(2)] for i in range(2)])
        nm = lambda H: 'Z2^2' if all(M[h][h] == e0 for h in H) else 'Z4' + str(sorted(H))
        print(name, 'W =', nm(W1), nm(W2), "W' =", nm(V1), nm(V2), '→', res, ex); sys.stdout.flush()
if __name__ == '__main__':
    MODE = sys.argv[1]
    for nme in sys.argv[2:] or ['Z8', 'Z4xZ2', 'Q8']: run(nme)
