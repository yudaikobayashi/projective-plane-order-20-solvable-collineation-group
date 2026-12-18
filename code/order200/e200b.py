# The P-orbit stage for |G| = 200 (the equations of e200.py): count all solutions by hash joins on autocorrelations.
# Here W_1 = W_2 = W and V_1 = V_2 = V; independent/pstage.cpp runs all (W_1, W_2, V_1, V_2).
#   rows:    auto_R(E_i1) + auto_R(E_i2) = T_W,  cross_R(E_11,E_21) + cross_R(E_12,E_22) = 25
#   columns: auto_L(E_1j) + auto_L(E_2j) = T_V,  cross_L(E_11,E_12) + cross_L(E_21,E_22) = 25
#   auto_R(E)(g) = Σ_x E(x)E(xg), cross_R(E,F)(g) = Σ_x E(x)F(xg), auto_L(E)(g) = Σ_x E(gx)E(x), cross_L(E,F)(g) = Σ_x E(gx)F(x).
import itertools, sys, ctypes
from collections import defaultdict
try: ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception: pass
from e200 import GR
def run(name):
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
    inv_ = {h for h in range(n) if M[h][h] == e0}
    subs = [H for H in sorted(subs, key=sorted) if inv_ <= H]
    comps = [c for c in itertools.product(range(6), repeat=8) if sum(c) == 10]
    aR = lambda E: tuple(sum(E[x] * E[M[x][g]] for x in range(n)) for g in range(n))
    aL = lambda E: tuple(sum(E[M[g][x]] * E[x] for x in range(n)) for g in range(n))
    cR = lambda E, F: tuple(sum(E[x] * F[M[x][g]] for x in range(n)) for g in range(n))
    cL = lambda E, F: tuple(sum(E[M[g][x]] * F[x] for x in range(n)) for g in range(n))
    AR = {c: aR(c) for c in comps}; AL = {c: aL(c) for c in comps}
    byR = defaultdict(list); byL = defaultdict(list)
    for c in comps: byR[AR[c]].append(c); byL[AL[c]].append(c)
    def pairs(by, A, H):
        T = tuple(25 + (20 if g == e0 else 0) - (5 if g in H else 0) for g in range(n)); out = defaultdict(list)
        for c in comps:
            for d in by.get(tuple(t - a for t, a in zip(T, A[c])), ()): out[c].append(d)
        return out
    for W in subs:
        Rp = pairs(byR, AR, W); print(name, 'row pairs', sum(len(v) for v in Rp.values()), len(Rp)); sys.stdout.flush()
        for V in subs:
            Cp = pairs(byL, AL, V); cnt = 0; ex = None; print(name, 'column pairs', sum(len(v) for v in Cp.values())); sys.stdout.flush()
            for E11, l12 in Rp.items():
                if E11 not in Cp: continue
                for E12 in l12:
                    if E12 not in Cp: continue
                    c1 = cL(E11, E12)
                    for E21 in Cp[E11]:
                        if E21 not in Rp: continue
                        r1 = cR(E11, E21); s22 = set(Rp[E21])
                        for E22 in Cp[E12]:
                            if E22 not in s22: continue
                            if all(a + b == 25 for a, b in zip(r1, cR(E12, E22))) and all(a + b == 25 for a, b in zip(c1, cL(E21, E22))):
                                cnt += 1
                                if DUMP: DUMP.write(' '.join(map(str, E11 + E12 + E21 + E22)) + '\n')
                                if ex is None: ex = (E11, E12, E21, E22)
            nm = lambda H: 'Z2^2' if all(M[h][h] == e0 for h in H) else 'Z4' + str(sorted(H))
            print(name, 'W =', nm(W), "W' =", nm(V), ' row pairs', sum(len(v) for v in Rp.values()), ' column pairs', sum(len(v) for v in Cp.values()), ' solutions', cnt, ' example', ex); sys.stdout.flush()
DUMP = open('Elist200_Z4xZ2.txt', 'w') if sys.argv[1:] == ['Z4xZ2', 'dump'] else None
for nme in [a for a in sys.argv[1:] if a != 'dump'] or ['Z8', 'Z4xZ2', 'Q8']: run(nme)
