"""Independent check: SL(2,5) inside SL(2,q) acting on PG(2,q) (block diag(A,1)).
Computes real orbit matrices, checks counting identities, and the mod-p V V^T relation."""
import sys, itertools, random, ctypes
try:
    ctypes.windll.kernel32.SetPriorityClass(ctypes.windll.kernel32.GetCurrentProcess(), 0x40)
except Exception:
    pass

class F:
    def __init__(s, q):
        s.q = q
        if q == 9:
            s.els = list(range(9))
            s.add = lambda x, y: ((x % 3 + y % 3) % 3) + 3 * ((x // 3 + y // 3) % 3)
            def mul(x, y):
                a, b, c, d = x % 3, x // 3, y % 3, y // 3
                return ((a * c - b * d) % 3) + 3 * ((a * d + b * c) % 3)
            s.mul = mul
        else:
            s.els = list(range(q))
            s.add = lambda x, y: (x + y) % q
            s.mul = lambda x, y: (x * y) % q
        s.inv = {a: b for a in s.els for b in s.els if s.mul(a, b) == 1}
        s.neg = {a: b for a in s.els for b in s.els if s.add(a, b) == 0}

def mm(K, A, B):
    return tuple(tuple(K.add(K.mul(A[i][0], B[0][j]), K.mul(A[i][1], B[1][j])) for j in range(2)) for i in range(2))

def find_sl25(K):
    I = ((1, 0), (0, 1))
    S = [((a, b), (c, d)) for a, b, c, d in itertools.product(K.els, repeat=4)
         if K.add(K.mul(a, d), K.neg[K.mul(b, c)]) == 1]
    def order(A):
        k, B = 1, A
        while B != I:
            B = mm(K, B, A); k += 1
        return k
    o5 = [A for A in S if order(A) == 5]; o4 = [A for A in S if order(A) == 4]
    rnd = random.Random(1)
    for _ in range(200000):
        A = rnd.choice(o5); B = rnd.choice(o4)
        G = {I}; fr = [I]; ok = True
        while fr and ok:
            nf = []
            for x in fr:
                for g in (A, B):
                    y = mm(K, x, g)
                    if y not in G:
                        G.add(y); nf.append(y)
                        if len(G) > 120: ok = False; break
                if not ok: break
            fr = nf
        if ok and len(G) == 120:
            return sorted(G)
    raise RuntimeError

def run(q, p=3):
    K = F(q); G = find_sl25(K); n = q
    def norm(v):
        for c in v:
            if c:
                ic = K.inv[c]; return tuple(K.mul(ic, x) for x in v)
    pts = sorted({norm(v) for v in itertools.product(K.els, repeat=3) if any(v)})
    pid = {x: i for i, x in enumerate(pts)}; P = len(pts)
    def app(A, v):
        return norm((K.add(K.mul(A[0][0], v[0]), K.mul(A[0][1], v[1])),
                     K.add(K.mul(A[1][0], v[0]), K.mul(A[1][1], v[1])), v[2]))
    act = [[pid[app(A, x)] for x in pts] for A in G]
    dot = lambda l, x: K.add(K.add(K.mul(l[0], x[0]), K.mul(l[1], x[1])), K.mul(l[2], x[2]))
    lines = [frozenset(pid[x] for x in pts if dot(l, x) == 0) for l in pts]
    lid = {L: i for i, L in enumerate(lines)}
    # orbits
    def orbs(N, img):
        o = [-1] * N; out = []
        for x in range(N):
            if o[x] >= 0: continue
            O = sorted({img(g, x) for g in range(120)})
            for y in O: o[y] = len(out)
            out.append(O)
        return o, out
    po, PO = orbs(P, lambda g, x: act[g][x])
    limg = lambda g, j: lid[frozenset(act[g][x] for x in lines[j])]
    lo, LO = orbs(P, limg)
    stabL = [sum(1 for g in range(120) if limg(g, O[0]) == O[0]) for O in LO]
    I_, J_ = len(PO), len(LO)
    a = [[len(lines[LO[J][0]] & set(PO[i])) for J in range(J_)] for i in range(I_)]
    b = [[len(LO[J]) * a[i][J] // len(PO[i]) for J in range(J_)] for i in range(I_)]
    assert all(len(LO[J]) * a[i][J] % len(PO[i]) == 0 for i in range(I_) for J in range(J_))
    for i in range(I_):
        for k in range(I_):
            s = sum(b[i][J] * a[k][J] for J in range(J_))
            assert s == len(PO[k]) + (n if i == k else 0)
    print(f'PG(2,{q}): point orbits {[len(O) for O in PO]}, line orbits {[len(O) for O in LO]}, line stabilizer orders {stabL}')
    print('  a =', a)
    R = [i for i in range(I_) if len(PO[i]) == 120]; S = [J for J in range(J_) if len(LO[J]) == 120]
    nonreg = [J for J in range(J_) if len(LO[J]) != 120]
    print(f'  regular point orbits k={len(R)}, regular line orbits {len(S)}; nonregular line stabilizers {[stabL[J] for J in nonreg]}')
    if R:
        V = [[a[i][J] for J in S] for i in R]
        VVt = [[sum(V[i][j] * V[k][j] for j in range(len(S))) for k in range(len(R))] for i in range(len(R))]
        Wn = [[sum(b[R[i]][J] * a[R[k]][J] for J in nonreg) for k in range(len(R))] for i in range(len(R))]
        print(f'  V V^T mod {p} =', [[x % p for x in r] for r in VVt], f' n mod {p} = {n % p}')
        print(f'  nonregular contribution mod {p} =', [[x % p for x in r] for r in Wn])
    return a

if __name__ == '__main__':
    for q in map(int, sys.argv[1:]):
        run(q)
