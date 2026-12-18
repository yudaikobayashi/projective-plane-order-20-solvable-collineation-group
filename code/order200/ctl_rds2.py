# Control (rds2.exe): the index-2 subgroups G = {(b, d) : d ∈ D0} of G_f in PG(2,q), q = 4, 8, 16.
# G is semiregular with 2 orbits on the points off l and on the lines not through c; the stabiliser of a line through c is N = {d = 0}. The plane exists, so solutions must be found. For f = 0 there should be none.
# (Adapted from the control for rdsdfs.exe: type (b) groups of an existing plane.)
# G_f = {(x,y) → (x + f(d) y + b, y + d)} fixes the flag (c, l) = ((1,0,0), z=0) of PG(2,q); f is an additive bijection of GF(q).
# G_f has order q^2 and is regular on the points off l and on the lines not through c (f is injective). Product (b,d)(b',d') = (b + b' + f(d) d', d + d'). N = {d = 0}.
# Non-abelian if f(d) d' is not symmetric. Expected: at least one solution each; f = 0 (translation group) is not regular on lines, so 0 solutions.
import random, subprocess, sys, itertools, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'order400'))   # rdsgen.py of code/order400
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

def wr(path, el, mul, Ns, nl):
    idx = {e: i for i, e in enumerate(el)}
    with open(path, 'w') as f:
        f.write(f'{len(el)} {len(Ns[0])}\n')
        for a in el: f.write(' '.join(str(idx[mul(a, b)]) for b in el) + '\n')
        for N in Ns: f.write(' '.join(str(idx[x]) for x in N) + '\n')
        f.write('1\n' + ' '.join('0' for _ in el) + '\n' + f'{nl}\n' + ('999\n999\n' * nl))
rng = random.Random(5)
for q in (4, 8, 16):
    F, add, mul = field(q); zero = 0
    k = {4: 2, 8: 3, 16: 4}[q]; basis = [1 << i for i in range(k)]
    D0 = [x for x in F if x < q // 2]          # top bit 0: an additive subgroup of index 2
    for trial in range(4):
        imgs = [0] * k if trial == 0 else (basis if trial == 1 else [rng.choice(F) for _ in basis])
        def f(x):
            s_ = 0
            for i in range(k):
                if x >> i & 1: s_ ^= imgs[i]
            return s_
        if trial and len({f(x) for x in F}) < q: continue
        el = [(b, d) for b in F for d in D0]
        m = lambda x, y: (x[0] ^ y[0] ^ mul(f(x[1]), y[1]), x[1] ^ y[1])
        abel = all(m(x, y) == m(y, x) for x in el for y in el)
        N = [(b, 0) for b in F]
        os.makedirs('rds_in', exist_ok=True); wr('rds_in/ctl2.txt', el, m, [N, N], 2)
        out = subprocess.run(['./rds2.exe', 'rds_in/ctl2.txt', '1'], capture_output=True, text=True).stdout.strip().split('\n')[-1]
        print('q =', q, 'f=0' if trial == 0 else ('abelian' if abel else 'non-abelian'), '|', out); sys.stdout.flush()
        assert ('solutions 0 ' in out) == (trial == 0)
