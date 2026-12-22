# Independent plain-Python check for Q = D20 (and a sample for Z2xZ10): for every row object r1 (ALL of them, no symmetry reduction)
# and every other row object with every column order, test  sum_j D_1j^-1 D_2j = 4Q - 4  directly.
import sys, itertools
NAME=sys.argv[1]; dih=NAME=="D20"; N=20; LIM=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
def mul(i,j):
    e,k=divmod(i,10); f,m=divmod(j,10)
    return ((e+f)%2)*10+(k+((10-m) if (dih and e) else m))%10
MT=[[mul(i,j) for j in range(N)] for i in range(N)]; INV=[MT[i].index(0) for i in range(N)]
rows=[[int(x) for x in l.split()] for l in open("rows_a0_%s.txt"%NAME.lower()) if len(l.split())==5]
B=lambda m:[q for q in range(N) if m>>q&1]
rb=[[B(m) for m in r] for r in rows]
perms=list(itertools.permutations(range(5)))
import random; random.seed(7)
todo=range(len(rows)) if len(rows)<=LIM else random.sample(range(len(rows)),LIM)
pairs=0; tested=0; bestmax=99
for a in todo:
    r1=rows[a]; b1=rb[a]
    for b in range(len(rows)):
        r2=rows[b]
        for p in perms:
            if any(r1[j]&r2[p[j]] for j in range(5)): continue
            tested+=1
            cnt=[0]*N
            for j in range(5):
                for d in b1[j]:
                    for d2 in rb[b][p[j]]: cnt[MT[INV[d]][d2]]+=1
            if all(c==4 for c in cnt[1:]): pairs+=1
            bestmax=min(bestmax,max(cnt))
print(NAME,"first rows tested",len(todo),"column-disjoint ordered candidates",tested,"compatible pairs",pairs,"smallest max-count seen",bestmax)
