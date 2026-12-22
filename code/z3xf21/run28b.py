# Extra workers for task 28 (same pieces as run28.py): take pieces from the top, skip any piece whose file exists.
import os, subprocess, sys
K, D = 64, 4
here = os.path.dirname(os.path.abspath(__file__))
for k in range(K - 1, -1, -1):
    out = os.path.join(here, 't28', 'piece_%d.txt' % k)
    try:
        fd = os.open(out, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        continue
    env = dict(os.environ, FANO='1', VSYM='1', ZCOL='1', TASKS='28:28', SPLIT='%d/%d/%d' % (k, K, D))
    env.pop('ONLY1', None); env.pop('ZX', None); env.pop('ZL', None)
    with os.fdopen(fd, 'w') as f:
        subprocess.run([os.path.join(here, 'zpsi.exe'), '21', '4', '1'], stdout=f, stderr=subprocess.DEVNULL, env=env, creationflags=0x40)
