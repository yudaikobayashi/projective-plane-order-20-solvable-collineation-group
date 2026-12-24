# d00_to_seeds.py — D_00 solutions (pi, g) -> seed lines for frow.exe (type (3,1): twists 0 0 0)
# walk b: G_b(-s) = (e, g[s][e]) with pi_s(e) = b
import itertools
perms=list(itertools.permutations(range(4)))
out=open('seeds31.txt','w')
for l in open('d00_sol.txt'):
    a=l.split(); pi=[0]+[int(x) for x in a[:4]]; g=[[0]*4]+[[int(ch) for ch in a[4][4*k:4*k+4]] for k in range(4)]
    W=[[None]*5 for _ in range(4)]
    for s in range(5):
        for e in range(4):
            W[perms[pi[s]][e]][(-s)%5]=e*5+g[s][e]
    out.write('0 0 0 | '+' '.join(str(x) for w in W for x in w)+'\n')
