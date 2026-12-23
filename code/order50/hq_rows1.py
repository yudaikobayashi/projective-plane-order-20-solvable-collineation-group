# hq_rows1.py ALPHA -- all rows 1 over H (gauged) for every form and c-configuration -> rows1_a<ALPHA>.txt
# line: <form index> <config name without spaces> | c of the 8 columns (-1 = U-block) | 8 cells "h.lam h.lam ..." separated by ;
import sys, time
from elq import cyc, check_even
from gm import Stage2F, build
from hq import forms, Lift, CONF
al = int(sys.argv[1])
G, els = cyc((10,), (5,)); same = lambda i, k: True; vf = lambda h: h % 5
units = [[j] for j in range(2 * al)] + [[2 * b, 2 * b + 1] for b in range(al, 4)]
out = open("rows1_a%d.txt" % al, "w"); summ = open("rows1_a%d.summary" % al, "w")
for fn, form in enumerate(forms(al)):
    G2, supp = build([list(form)], 1)
    assert check_even(G2, supp, same, 20, 5)
    S = Stage2F(G2, supp, same, 20, 5, order=[0, 1])
    for name, cs in CONF[al].items():
        L = Lift(G, 5, 8, units, [([2 * b, 2 * b + 1], cs[b - al], vf) for b in range(al, 4)])
        cc = [-1] * (2 * al) + [cs[b - al] for b in range(al, 4) for _ in range(2)]
        n1 = 0; n1l = 0
        for x in S.cand[0]:
            row1 = [[] for _ in range(8)]
            for a, (j, p) in enumerate(S.E[0]): row1[j].append(p if x[a] == 1 else (p + 5) % 10)
            n1 += 1
            for lam1 in L.lifts(row1, True, False):
                n1l += 1
                out.write("%d %s | %s | %s\n" % (fn, name.replace(" ", ""), " ".join(map(str, cc)),
                          ";".join(" ".join("%d.%d" % (h, l) for h, l in zip(row1[j], lam1[j])) for j in range(8))))
        summ.write("%d %s form %s rows-1 (Z10-level) %d rows 1 over H %d\n" % (fn, name, form, n1, n1l)); summ.flush()
out.close()
