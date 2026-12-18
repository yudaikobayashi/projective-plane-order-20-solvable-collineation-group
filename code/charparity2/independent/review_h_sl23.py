# n=20 enumeration for SL(2,3): l\{C} G-sets of size 20, stabilizers contain z
import review_h_2o as R
reps,irr,fs=R.analyse(R.G24,'SL(2,3)')
G=R.G24; z=R.z; e=R.e
rho=next(a for a in G if R.order(a)==3)
Z3=[H for H in reps if len(H)==3][0]; one=[H for H in reps if len(H)==1][0]
assert R.fixG(Z3,rho,G)==2
base=[frozenset(G),Z3,Z3]+[one]*16
cand=[H for H in reps if z in H and 24//len(H)<=20]
sols=[]
def rec(i,rem,cur):
    if rem==0: sols.append(cur); return
    if i==len(cand): return
    L=24//len(cand[i])
    for k in range(rem//L+1): rec(i+1,rem-k*L,cur+[cand[i]]*k)
rec(0,20,[])
q8a=next(a for a in G if R.order(a)==4)
for s in sols:
    f3=sum(R.fixG(H,rho,G) for H in s)
    lem=all((len(H)&-len(H))<=4 for H in s)
    b=R.check(base+s,G,irr,fs,5)
    if f3==2 and not b:
        print('survivor',sorted(24//len(H) for H in s),'lemma16.1',lem,'f4=',sum(R.fixG(H,q8a,G) for H in base+s))
