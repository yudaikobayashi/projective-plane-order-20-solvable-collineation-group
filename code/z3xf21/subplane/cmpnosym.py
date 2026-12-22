import sys; sys.path.insert(0,'.')
from filt import parse
from expand import raw, canon
ns=set()
for fn in ('nosym_p0.txt','nosym_p1.txt','nosym_p2.txt'):
    for l in open(fn):
        if '|' in l: ns.add(canon(parse(l)))
print('nosym solutions',len(ns),'expanded classes',len(raw),'equal',ns==raw)
