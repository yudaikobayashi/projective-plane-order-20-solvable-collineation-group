# Control: does rdsdfs.exe find solutions for the type (b) groups of actual planes?
# In PG(2,q), the group G_f = {(x,y) -> (x + f(d) y + b, y + d)} fixing the flag (c, l) = ((1,0,0), z=0); f is an additive bijection of GF(q).
# G_f has order q^2 and is regular on the points off l and on the lines not through c (as f is injective). Product (b,d)(b',d') = (b + b' + f(d) d', d + d'). N = {d = 0}.
# Non-abelian unless f(d) d' is symmetric. Expected: solutions in every case, except f = 0 (translation group, not regular on lines) for q even: 0 solutions.
import random, subprocess, sys, itertools
from rdsgen import write
def field(q):
    if q in (5, 7, 11, 13): return list(range(q)), (lambda a, b: (a + b) % q), (lambda a, b: a * b % q)
    if q in (4, 8, 16):
        k = {4: 2, 8: 3, 16: 4}[q]; poly = {2: 0b111, 3: 0b1011, 4: 0b10011}[k]
        def mul(a, b):
            r = 0
            while b:
                if b & 1: r ^= a
                a <<= 1; b >>= 1
                if a >> k: a ^= poly
            return r
        return list(range(q)), (lambda a, b: a ^ b), mul
    if q == 9:
        el = [(a, b) for a in range(3) for b in range(3)]
        return el, (lambda x, y: ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)), (lambda x, y: ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3))
rng = random.Random(3)
for q in (4, 5, 7, 8, 9, 16):
    F, add, mul = field(q); zero = F[0]
    # additive map f: random images of a basis over the prime field
    p = [r for r in (2, 3, 5, 7) if q % r == 0][0]
    basis = []; span = {zero}
    for x in F:
        if x not in span:
            basis.append(x); span = {add(s, t) for s in span for t in [zero] + [y for y in [x]] } ; 
            # close under multiples
            ch = True
            while ch:
                new = {add(s, x) for s in span} | span; ch = len(new) > len(span); span = new
    def coords(x):
        for cs in itertools.product(range(p), repeat=len(basis)):
            s = zero
            for c, b in zip(cs, basis):
                for _ in range(c): s = add(s, b)
            if s == x: return cs
    C = {x: coords(x) for x in F}
    res = []
    for trial in range(8):
        if trial == 0: imgs = [zero] * len(basis)
        elif trial == 1: imgs = basis[:]
        else: imgs = [rng.choice(F) for _ in basis]
        def f(x):
            s = zero
            for c, b in zip(C[x], imgs):
                for _ in range(c): s = add(s, b)
            return s
        inj = len({f(x) for x in F}) == q
        if trial > 0 and not inj: continue
        el = [(b, d) for b in F for d in F]
        m = lambda x, y: (add(add(x[0], y[0]), mul(f(x[1]), y[1])), add(x[1], y[1]))
        abel = all(m(x, y) == m(y, x) for x in el for y in el)
        write('rds_in/ctl.txt', el, m, [(b, zero) for b in F])
        out = subprocess.run(['./rdsdfs.exe', 'rds_in/ctl.txt', '1' if q >= 9 else '0'], capture_output=True, text=True).stdout.strip().split('\n')[-1]
        res.append(('f=0' if trial == 0 else ('abelian' if abel else 'nonabelian')) + ': ' + out)
        if trial == 0: assert q % 2 or 'solutions 0 ' in out      # for q odd the abstract group with f = 0 is isomorphic to that with f = id and has solutions
        elif True: assert 'solutions 0 ' not in out
    print('q =', q, '|', ' / '.join(res)); sys.stdout.flush()
