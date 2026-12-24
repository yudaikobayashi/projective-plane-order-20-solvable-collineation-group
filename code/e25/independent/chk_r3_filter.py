# 行 3 の別経路: 行 1 と両立する関数の一覧(Rust の dump、v = 0..3 すべて)を Python で定義から再検査し、
# 2 行の配列ごとに「行 2 の 20 個の関数とも 5 か所ずつ一致する」ものだけ残す。e3.log(半分ずつの照合、40 個の計数)と比べる。
import itertools
import numpy as np
from collections import defaultdict, Counter
perms = list(itertools.permutations(range(4)))
H = 5
def funcs(row):
    return [tuple(perms[row[b][(k - u) % H]][i] for b in range(4) for k in range(H)) for u in range(H) for i in range(4)]
def parse(xs):
    return [[xs[r*20 + b*5: r*20 + b*5 + 5] for b in range(4)] for r in range(len(xs)//20)]
def agree(f, g): return sum(1 for x, y in zip(f, g) if x == y)
def auto(f):
    return all(sum(1 for b in range(4) for k in range(5) if f[b*5+k] == f[b*5+(k-u)%5]) == 5 for u in range(1, 5))
ids = [int(x) for x in open('h5/r1_109.ids')]
r1 = open('h5/r1.txt').read().splitlines()
comp = defaultdict(list)
for l in open('h5/dump109.txt'):
    i, s = l.split()
    comp[ids[int(i)]].append(tuple(int(c) for c in s))
# 再検査: 行 1 の 20 個と 5 か所ずつ(numpy で一括)
C = {cid: np.array(fs, dtype=np.int8) for cid, fs in comp.items()}
nbad = 0
for cid in ids:
    F1 = np.array(funcs(parse(list(map(int, r1[cid].split())))[0]), dtype=np.int8)
    ag = (C[cid][:, None, :] == F1[None, :, :]).sum(-1)
    nbad += int((ag != 5).any(axis=1).sum())
print("dumped functions", sum(len(v) for v in comp.values()), "violations vs row 1:", nbad)
e2 = {int(x.split()[0]): list(map(int, x.split()[2:6])) for x in open('h5/e2.log')}
mm = sum(1 for cid in ids if [int((C[cid][:, 0] == v).sum()) for v in range(4)] != e2[cid])
print("classes whose per-v counts differ from e2.log:", mm)
e3 = [list(map(int, x.split()[2:6])) for x in sorted(open('h5/e3.log'), key=lambda l: int(l.split()[0]))]
dist = Counter(); diff = 0; nauto = 0
for j, l in enumerate(open('h5/e2.sol')):
    xs = list(map(int, l.split()))
    cid, arr = xs[0], parse(xs[1:])
    F2 = np.array(funcs(arr[1]), dtype=np.int8)
    ag = (C[cid][:, None, :] == F2[None, :, :]).sum(-1)
    surv = [tuple(int(x) for x in f) for f in C[cid][(ag == 5).all(axis=1)]]
    cnt = [sum(1 for f in surv if f[0] == v) for v in range(4)]
    nauto += sum(1 for f in surv if auto(f))
    dist[tuple(cnt)] += 1
    if cnt != e3[j]: diff += 1
print("2-row arrays", sum(dist.values()), "per-v survivor counts", dict(dist), "differ from e3.log:", diff, "autocorrelated survivors:", nauto)
