# account.py -- accounting of the three full runs over the 1,471,625 classes, from the compressed logs.
# Run in code/d20:  python account.py
# Checks: every class occurs exactly once and is finished; no class is complete; no 6-row matrix occurs;
# run B of Program 2 agrees with Program 1 class by class; the totals of Program 2's own enumeration.
import gzip, collections, glob
N = 1471625

def read(names, program):
    d = {}
    for f in names:
        with gzip.open(f, 'rt') as h:
            for line in h:
                if line[0] != 'C': continue
                w = line.split(); assert w[-1] == 'ok'
                i = int(w[1]); assert i not in d and 0 <= i < N
                if program == 1: row4, row5, maxrows, nodes, complete = map(int, w[2:7])
                else:
                    row4, row5, row6, row7, maxrows, nodes, complete = map(int, w[2:9])
                    assert row6 == row7 == 0
                d[i] = (row4, row5, maxrows, nodes, complete)
    assert len(d) == N
    return d

def show(name, d):
    hist = collections.Counter(v[2] for v in d.values())
    print(f"{name}: classes {len(d)}  4th rows {sum(v[0] for v in d.values())}  5th rows {sum(v[1] for v in d.values())}"
          f"  classes by largest number of rows {dict(sorted(hist.items()))}  complete {sum(v[4] for v in d.values())}"
          f"  nodes {sum(v[3] for v in d.values())}  largest class {max(v[3] for v in d.values())} nodes")

p = read([f'logs/part{i}.log.gz' for i in range(4)], 1); show('Program 1       ', p)
a = read([f'independent/logs/a{i}.log.gz' for i in range(4)], 2); show('Program 2, run A', a)
b = read([f'independent/logs/b{i}.log.gz' for i in range(4)], 2); show('Program 2, run B', b)
print('Program 1 against run B: classes with a different line (rows, largest number of rows, nodes, complete):', sum(p[i] != b[i] for i in range(N)))

ext = {}
for i in range(4):
    for line in open(f'logs/ext{i}.txt'):
        w = line.split(); ext[int(w[0])] = w[1]; assert 'row6=0' in line
assert ext == {i: 'refuted' for i, v in p.items() if v[2] >= 5}
print('classes with 5 rows in ext*.txt:', len(ext), '(the same classes as in the logs; no 6th row)')

tasks = set(); count = reps = nodes = 0
for f in sorted(glob.glob('independent/logs/d20.enum?.log')):
    for line in open(f):
        w = line.split()
        if w[0] == 'T' and w[-1] == 'ok':
            assert (w[1], w[2]) not in tasks
            tasks.add((w[1], w[2])); count += int(w[4]); reps += int(w[6]); nodes += int(w[8])
print(f'Program 2, enumeration: tasks {len(tasks)}  orthomorphisms {count}  representatives {reps}  nodes {nodes}')
