# sensitivity of the control: add one regular orbit; and drop the sign (-1)^{r/2} in Q2
import review_h_2o as R, itertools
orig_check=R.check
def run(p,G,irr,fs,name):
    cap={}
    def spy(stabs,G_,irr_,fs_,p_,verbose=False):
        cap.setdefault('s',[]).append(stabs); return orig_check(stabs,G_,irr_,fs_,p_)
    R.check=spy; R.control(p,G,name,irr,fs); R.check=orig_check
    one=frozenset([R.e])
    for st in cap['s'][:1]:
        print('  +1 regular orbit:',orig_check(st+[one],G,irr,fs,p))
        # nosign Q2
        n=len(G); bad=0
        for k,c in irr.items():
            if abs(c[R.e]-1)<1e-9 and fs[k]==1:
                sel=[H for H in st if all(abs(c[h]-1)<1e-9 for h in H)]
                prod=1
                for H in sel: prod*=n//len(H)
                if not R.qr(prod,p): bad+=1
        print('  Q2 without sign: failures',bad)
reps,irr,fs=R.analyse(R.G48,'2O')
for p in (7,23): run(p,R.G48,irr,fs,'2O')
reps,irr24,fs24=R.analyse(R.G24,'SL(2,3)')
for p in (7,11): run(p,R.G24,irr24,fs24,'SL(2,3)')
