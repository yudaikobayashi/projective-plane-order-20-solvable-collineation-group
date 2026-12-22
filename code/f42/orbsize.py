# orbsize.py p e m labA depth file : sum of orbit sizes of the VSYM states (to compare with the NOVSYM count)
import sys, os
FA = 0 if os.environ.get('ONLYB') else 1; FB = 0 if os.environ.get('ONLYA') else 1
from math import factorial as F
p, e, m, labA, d = map(int, sys.argv[1:6])
nA = (p - 1) // 2; NC = nA + (p if e else 0); NL = p * (1 + 2 * e) - 2; norb = (NL - 1) // m
labcol = nA if e else labA - 1
tot = 0; n = 0
for line in open(sys.argv[6]):
    v = list(map(int, line.split())); n += 1
    ta, tb = set(), set()
    for l in range(NL):
        for c in range(NC):
            x = v[l * NC + c]
            if x > 0 and c != labcol:
                (ta if c < nA else tb).add((x - 1) // m + 1)
    if e:
        a = len(ta); b = len([o for o in tb if o > d])
        tot += (m**a * F(norb) // F(norb - a) if FA else 1) * (m**b * F(norb - d) // F(norb - d - b) if FB else 1)
    else:
        a = len([o for o in ta if o > d])
        tot += m**a * F(norb - d) // F(norb - d - a)
print("states", n, "sum of orbit sizes", tot)
