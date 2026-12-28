# five_rows.py -- a (G, 5, 1)-difference matrix over the dihedral group G of order 20 (a 3-clique of its orthomorphism graph).
# Element k (0..9) is r^k, element 10 + k is r^k s; s r = r^-1 s.  Run: python five_rows.py
ROWS = """0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0
0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19
0 2 5 10 16 1 4 12 11 19 18 7 3 14 17 9 8 6 13 15
0 3 11 9 8 15 1 13 19 16 6 14 7 5 2 12 18 4 17 10
0 4 16 15 12 7 3 14 6 18 11 10 17 2 8 19 1 13 5 9"""
def mul(a, b):
    i, u, j, v = a % 10, a // 10, b % 10, b // 10
    return (i - j if u else i + j) % 10 + 10 * (u ^ v)
def inv(a): return next(b for b in range(20) if mul(a, b) == 0)
rows = [list(map(int, l.split())) for l in ROWS.splitlines()]
assert all(mul(mul(a, b), c) == mul(a, mul(b, c)) for a in range(20) for b in range(20) for c in range(20))
for f in range(5):
    for g in range(5):
        if f != g: assert {mul(inv(x), y) for x, y in zip(rows[f], rows[g])} == set(range(20))
print('five rows over the dihedral group of order 20: all 20 ordered pairs of rows have each quotient exactly once')
