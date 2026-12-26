"""orbmat_n20_raw.txt (enum.exe: 'a0 | w | c0: A_0 c1: A_1 ... : A_5') -> orbmat_n20.txt ('idx a0 | C | W | rows').
z3sym20.load() re-checks every S-level equation on the result.  usage: python -I mkorbmat20.py"""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
out = open(os.path.join(HERE, "orbmat_n20.txt"), "w")
for k, l in enumerate(open(os.path.join(HERE, "orbmat_n20_raw.txt"))):
    p = [x.strip() for x in l.split("|")]
    a0 = int(p[0]); W = p[1]; toks = [r.split() for r in p[2].split(":")]
    C = [int(toks[0][0])]; A = []
    for t in toks[1:]:
        if len(t) == 7: A.append(t[:6]); C.append(int(t[6]))
        else: A.append(t)
    assert len(C) == 6 and len(A) == 6
    out.write(f"{k} {a0} | {' '.join(map(str, C))} | {W} | {' / '.join(' '.join(r) for r in A)}\n")
out.close()
