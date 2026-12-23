# status_z6.py — Z6 の段 C の進み具合(ログ 2 本 + skip_z6.txt)
import re,glob
skip=set(map(int,open('skip_z6.txt').read().split()))
done={}; bad=[]
for fn in ('orbc2_z6.log','orbc2_z6_b.log','orbc2_z6_dual.log','orbc2_z6_dual_b.log'):
    try:
        for line in open(fn):
            m=re.match(r'rec (\d+) .*depth ((?:\d+ )+)nodes (\d+) sols (\d+) sec ([\d.]+) END',line)
            if m:
                done[int(m.group(1))]=(list(map(int,m.group(2).split())),int(m.group(4)),float(m.group(5)))
    except FileNotFoundError: pass
need=[i for i in range(320) if i not in skip]
rem=[i for i in need if i not in done]
mx=[max((d[0][k] for d in done.values()),default=0) for k in range(10)]
print('direct: %d of %d done, remaining %d; transposes done directly: %d of %d'%(len(need)-len(rem),len(need),len(rem),len([i for i in skip if i in done]),len(skip)))
print('sols total',sum(d[1] for d in done.values()),' cpu %.0f s'%sum(d[2] for d in done.values()),' max partial counts by rows 2..:',mx[1:6])
print('remaining in [0,138):',len([i for i in rem if i<138]),' in [138,320):',len([i for i in rem if i>=138]))
