# 実在の配列の先頭 t 行から ext が見つけた新しい行の中に、実在の第 t+1 行(20 個の関数の集合として)があるか
import sys, itertools
import pgctrl
def rowset(row, h):
    fs = pgctrl.funcs([row], h)
    return frozenset(f for _, f in fs)
full, sol, h = sys.argv[1], sys.argv[2], int(sys.argv[3])
lines = [list(map(int, l.split())) for l in open(full)]
real = lines[3]
n = 4 * h
rows = [[real[a*n + b*h:a*n + b*h + h] for b in range(4)] for a in range(4)]
found = {}
for l in open(sol):
    xs = list(map(int, l.split()))
    i, arr = xs[0], xs[1:]
    t = i + 1
    last = arr[t*n:(t+1)*n]
    r = [last[b*h:(b+1)*h] for b in range(4)]
    if rowset(r, h) == rowset(rows[t], h): found[t] = found.get(t, 0) + 1
for t in (1, 2, 3):
    print(f"{full}: t = {t}: real row {t+1} found {found.get(t, 0)} times")
