# Writes inputs for rdsdfs.exe. write(path, elements, mul, N). Run directly: control inputs for abelian groups in rds_in/.
import itertools, os
def write(path, el, mul, N):
    idx = {e: i for i, e in enumerate(el)}
    with open(path, 'w') as f:
        f.write(f'{len(el)} {len(N)}\n' + ' '.join(str(idx[x]) for x in N) + '\n')
        for a in el: f.write(' '.join(str(idx[mul(a, b)]) for b in el) + '\n')
def ab(mods):
    el = list(itertools.product(*[range(m) for m in mods]))
    return el, (lambda x, y: tuple((a + b) % m for a, b, m in zip(x, y, mods)))
if __name__ == '__main__':
    os.makedirs('rds_in', exist_ok=True)
    for name, mods, Nf in [('c_Z4xZ4', (4, 4), lambda x: all(a % 2 == 0 for a in x)), ('c_Z2^4', (2, 2, 2, 2), lambda x: x[2] == 0 and x[3] == 0),
                           ('c_Z5xZ5', (5, 5), lambda x: x[0] == 0), ('c_Z6xZ6', (6, 6), lambda x: x[0] == 0), ('c_Z4^3', (4, 4, 4), lambda x: all(a % 2 == 0 for a in x)),
                           ('c_Z3^4', (3, 3, 3, 3), lambda x: x[0] == 0 and x[1] == 0), ('c_Z7xZ7', (7, 7), lambda x: x[0] == 0),
                           ('c_Z10xZ10', (10, 10), lambda x: x[0] == 0), ('c_Z4^4', (4, 4, 4, 4), lambda x: all(a % 2 == 0 for a in x)),
                           ('c_Z2^3xZ8', (2, 2, 2, 8), lambda x: x[3] % 4 == 0 and x[2] == 0 and x[1] == 0 if False else (x[0] == 0 and x[3] % 2 == 0 and True) and False)]:
        el, mul = ab(mods); N = [x for x in el if Nf(x)]
        if N: write(f'rds_in/{name}.txt', el, mul, N)
