# account.py -- accounting for Theorem T31 (first author's side), and a comparison with independent/.
#
#   python account.py prep        writes acc_in.txt  (seeds, classes and their transposes, in the input format of canon2)
#   canon2 acc_in.txt acc_out.txt (canonical form of every line)
#   python account.py check       reads the logs and acc_out.txt, prints the report (kept in account.log)
#
# What is checked:
#  1. every seed of work31.txt (logs run31b/*.log, run31c/s*.log) and of workdead.txt (logs run31d/*.log) has a finished
#     search (for a seed split at the root: all pieces) with stage A = 0 and full = 0; the same for the seeds of
#     seeds_alive.txt that were run in run31/*.log, and for dead_sample.txt (run31c/dead_*.log);
#  2. every class of classes.txt (the 3,178 classes of S blocks satisfying Lemma A) is settled: the class itself or its
#     transpose is the class of a seed with a finished search and stage A = 0;
#  3. classes.txt is a subset of d00x_classes.txt (second enumeration), and the classes of d00x_classes.txt outside it
#     all contain a walk that stays in one class (Lemma A);
#  4. the classes and the transpose map of independent/classes.txt are the same as here, and the two completion programs
#     have the same number of candidates for every class that both have run.
import sys, re, glob, os, collections

def read_seeds(fn):
    out = []
    for l in open(fn):
        if '|' not in l: continue
        out.append(tuple(int(x) for x in l.split('|')[1].split()[:20]))
    return out

def transpose(g):          # g: 20 points, walk j = g[5j..5j+4]; point = 5 * class + x
    t = [0] * 20
    for j in range(4):
        for s in range(5):
            r, x = divmod(g[5 * j + s], 5)
            t[5 * r + s] = 5 * j + x
    return tuple(t)

def connected(g):          # bipartite graph walks - classes
    comp = list(range(8))
    for j in range(4):
        for s in range(5):
            a, b = comp[j], comp[4 + g[5 * j + s] // 5]
            if a != b: comp = [a if c == b else c for c in comp]
    return len(set(comp)) == 1

def lemma_a(g):            # no walk stays in one class
    return all(len(set(p // 5 for p in g[5 * j:5 * j + 5])) > 1 for j in range(4))

def parse_logs(files):
    d = collections.defaultdict(list)
    for f in files:
        for l in open(f):
            m = re.match(r'seed (\d+) cand (\d+) nodes (\d+) stageA (\d+) full (\d+)(?: ms (-?\d+))?(?: split (\d+)/(\d+))?', l)
            if m:
                g = m.groups()
                d[int(g[0])].append((int(g[2]), int(g[3]), int(g[4]), int(g[6] or 0), int(g[7] or 1)))
            elif not l.startswith('RANGE'):
                print('unexpected line in', f, ':', l.strip())
    return d

def finished(d, i):        # (finished?, nodes, stage A, full) for seed i
    if i not in d: return (False, 0, 0, 0)
    whole = [x for x in d[i] if x[4] == 1]
    if whole: return (True, whole[0][0], max(x[1] for x in d[i]), max(x[2] for x in d[i]))
    for M in set(x[4] for x in d[i]):
        if set(x[3] for x in d[i] if x[4] == M) == set(range(M)):
            return (True, sum(x[0] for x in d[i] if x[4] == M), max(x[1] for x in d[i]), max(x[2] for x in d[i]))
    return (False, 0, 0, 0)

SETS = [('run31', 'seeds_alive.txt', ['run31/*.log']),
        ('work31', 'work31.txt', ['run31b/*.log', 'run31c/s*.log']),
        ('workdead', 'workdead.txt', ['run31d/*.log']),
        ('dead_sample', 'dead_sample.txt', ['run31c/dead_*.log'])]

def load():
    items = []             # (tag, index, seed)
    for tag, fn, _ in SETS:
        for i, g in enumerate(read_seeds(fn)): items.append((tag, i, g))
    cl = [tuple(int(x) for x in l.split()) for l in open('classes.txt')]
    for i, g in enumerate(cl): items.append(('class', i, g))
    ind = []
    for l in open('independent/classes.txt'):
        v = [int(x) for x in l.split()]
        ind.append((v[0], v[1], v[2], v[3], tuple(v[4:24])))
    for (i, a, dis, t, g) in ind: items.append(('ind', i, g))
    return items, cl, ind

def main():
    items, cl, ind = load()
    if sys.argv[1] == 'prep':
        with open('acc_in.txt', 'w') as f:
            for tag, i, g in items:
                f.write('0 0 0 | ' + ' '.join(map(str, g)) + '\n')
                f.write('0 0 0 | ' + ' '.join(map(str, transpose(g))) + '\n')
        print('wrote acc_in.txt,', 2 * len(items), 'lines'); return
    can = [tuple(int(x) for x in l.split()) for l in open('acc_out.txt')]
    assert len(can) == 2 * len(items)
    C = {}; CT = {}
    for k, (tag, i, g) in enumerate(items): C[(tag, i)] = can[2 * k]; CT[(tag, i)] = can[2 * k + 1]
    # classes
    cls = set(cl)
    assert all(C[('class', i)] == g for i, g in enumerate(cl)), 'classes.txt is not canonical'
    T = {g: CT[('class', i)] for i, g in enumerate(cl)}
    assert set(T.values()) == cls and all(T[T[g]] == g for g in cls)
    dis = set(g for g in cls if not connected(g))
    print('classes', len(cls), ' Lemma A holds for all:', all(lemma_a(g) for g in cls), ' self-transpose', sum(1 for g in cls if T[g] == g),
          ' block-diagonal', len(dis), ' others', len(cls) - len(dis))
    # logs
    done = set(); total_nodes = 0; total_runs = 0; cand1 = {}
    for tag, fn, pats in SETS:
        files = sorted(f for p in pats for f in glob.glob(p))
        d = parse_logs(files)
        for f in files:
            for l in open(f):
                m = re.match(r'seed (\d+) cand (\d+) ', l)
                if m: cand1.setdefault(C[(tag, int(m.group(1)))], set()).add(int(m.group(2)))
        seeds = read_seeds(fn); nfin = 0; nz = 0; nodes = 0; mx = 0
        for i in range(len(seeds)):
            ok, n, a, b = finished(d, i)
            if not ok: continue
            nfin += 1; nodes += n; mx = max(mx, n)
            if a or b: nz += 1
            else: done.add(C[(tag, i)])
        total_nodes += nodes; total_runs += nfin
        csel = set(C[(tag, i)] for i in range(len(seeds)) if finished(d, i)[0])
        print('%-12s seeds %5d  finished %5d  with stage A > 0 or full > 0: %d  classes %5d  nodes %d  (max %d)' % (tag, len(seeds), nfin, nz, len(csel), nodes, mx))
        if tag == 'run31':
            df = set(tuple(int(x) for x in l.split('|')[0].split()) for l in open('done_first.txt'))
            print('             classes of the finished seeds = done_first.txt:', csel == df)
        if tag == 'workdead': print('             classes of workdead.txt = the block-diagonal classes:', csel == dis)
    print('finished searches', total_runs, ' nodes', total_nodes)
    assert done <= cls
    settled = set(g for g in cls if g in done or T[g] in done)
    itself = set(g for g in cls if g in done)
    print('classes settled (itself or transpose finished with stage A = 0):', len(settled), 'of', len(cls), ' itself:', len(itself))
    print('   block-diagonal: settled', len(settled & dis), 'of', len(dis), ' others: settled', len(settled - dis), 'of', len(cls - dis))
    # second enumeration
    dx = set(tuple(int(x) for x in l.split()) for l in open('d00x_classes.txt'))
    print('d00x_classes.txt', len(dx), ' contains classes.txt:', cls <= dx, ' the others violate Lemma A:', all(not lemma_a(g) for g in dx - cls),
          ' Lemma A classes of d00x = classes.txt:', set(g for g in dx if lemma_a(g)) == cls)
    # independent
    ic = {i: C[('ind', i)] for (i, a, dd, t, g) in ind}
    print('independent/classes.txt', len(ind), ' distinct classes', len(set(ic.values())), ' = d00x_classes.txt:', set(ic.values()) == dx,
          ' Lemma A flag = 1 exactly for classes.txt:', set(ic[i] for (i, a, dd, t, g) in ind if a) == cls,
          ' transpose column agrees:', all(ic[t] == CT[('ind', i)] for (i, a, dd, t, g) in ind),
          ' disconnected flag agrees:', all((dd == 1) == (not connected(g)) for (i, a, dd, t, g) in ind))
    # numbers of candidates (walks up to translation and rotation) per class in the two programs
    cand2 = {}
    for f in glob.glob('independent/main_*.log') + glob.glob('independent/p2_*.log') + glob.glob('independent/old/main_*.log'):
        for l in open(f):
            v = l.split()
            if v and v[0] in ('C', 'ABORT'): cand2.setdefault(ic[int(v[1])], set()).add(int(v[3]))
    common = set(cand1) & set(cand2)
    print('numbers of candidates: classes in the logs here', len(cand1), ' in independent/', len(cand2), ' common', len(common),
          ' equal:', sum(1 for c in common if cand1[c] == cand2[c]), ' range', min(min(x) for x in cand1.values()), max(max(x) for x in cand1.values()))

if __name__ == "__main__": main()
