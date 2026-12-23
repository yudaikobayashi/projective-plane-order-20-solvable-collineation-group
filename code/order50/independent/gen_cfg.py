# n=20 の模型の設定ファイルを作る(独立再計算 indep50)。
# H = Z5 x Z5 x Z2、元 (lam, v, e) の番号 = lam + 5v + 25e。
# U = {(lam,0,0)}、z = (0,0,1)、V_c = {(-c v, v, 0)}。W = U x <z>、W'_b = (列の部分群) x <z>。
import os, sys
D = os.path.dirname(os.path.abspath(__file__))
N = 50
def idx(l, v, e): return (l % 5) + 5 * (v % 5) + 25 * (e % 2)
def comp(i): return (i % 5, (i // 5) % 5, i // 25)
tab = [[idx(*(a + b for a, b in zip(comp(i), comp(j)))) for j in range(N)] for i in range(N)]
def sub(gens):
    S = {0}
    while True:
        T = S | {tab[a][g] for a in S for g in gens}
        if T == S: return sorted(S)
        S = T
Z = [0, 25]
Ug = idx(1, 0, 0)
def Vg(c): return idx(-c, 1, 0)
U = sub([Ug]); W = sub([Ug, 25])
def Wsub(s):  # s = 'U' or int c
    return sub([Ug, 25]) if s == 'U' else sub([Vg(s), 25])
# 型ごと: (名前, 列の部分群の並び, 行3の候補 W3 の並び)
types = {
    't4_a4':    (['U', 'U', 'U', 'U'], ['U']),
    't31_a1':   (['U', 0, 0, 0], [0]),
    't31_a3':   (['U', 'U', 'U', 0], ['U', 0]),
    't22_a2':   (['U', 'U', 0, 0], ['U', 0]),
    't211_a1':  (['U', 0, 0, 1], [0, 1]),
    't211_a2':  (['U', 'U', 0, 1], ['U', 0, 1]),
    't1111_a1': (['U', 0, 1, 2], [0, 1, 2]),
}
for name, (cols, w3s) in types.items():
    with open(os.path.join(D, 'cfg', name + '.cfg'), 'w') as f:
        f.write(f'order {N}\nn 20\ntable\n')
        for r in tab: f.write(' '.join(map(str, r)) + '\n')
        f.write('W ' + ' '.join(map(str, [len(W)] + W)) + '\n')
        f.write('Z ' + ' '.join(map(str, [len(Z)] + Z)) + '\n')
        f.write(f'blocks {len(cols)}\n')
        for c in cols:
            s = Wsub(c); f.write('Wp ' + ' '.join(map(str, [len(s)] + s)) + '\n')
        f.write(f'w3count {len(w3s)}\n')
        for c in w3s:
            s = Wsub(c); f.write('W3 ' + ' '.join(map(str, [len(s)] + s)) + '\n')
        # W = U x <z> を保つ自己同型: (lam, v, e) -> (a lam + b v, d v, e)
        auts = []
        for a in range(1, 5):
            for d in range(1, 5):
                for b in range(5):
                    auts.append([idx(a * l + b * v, d * v, e) for (l, v, e) in map(comp, range(N))])
        f.write(f'auts {len(auts)}\n')
        for au in auts: f.write('aut ' + ' '.join(map(str, au)) + '\n')
        f.write('end\n')
print('ok')
