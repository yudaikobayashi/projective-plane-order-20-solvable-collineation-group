# Knuth estimates of the tree sizes of the remaining inputs of run200.py (one at a time, Idle).
import subprocess, os, sys
from run200 import cases, columns, base
done = {}
for l in open('run200.log', encoding='utf-8'):
    k, r = l.rstrip('\n').split(' | '); done[k] = r
tot = 0
with open('est200.log', 'w', encoding='utf-8') as out:
    for name, el, mul, Ns, stab, z25, rs in cases():
        cols = columns(stab, z25, rs)
        if all(f'{name} C{ci}' in done for ci in range(len(cols))): continue
        b = base(el, mul, Ns)
        for ci, (E11, E21) in enumerate(cols):
            key = f'{name} C{ci}'
            if key in done: continue
            open('rds_in/e200.txt', 'w').write(b + '1\n' + ' '.join(map(str, E11)) + '\n' + ' '.join(map(str, E21)) + '\n')
            r = subprocess.run(['./rds2.exe', 'rds_in/e200.txt', '0', '2000'], capture_output=True, text=True, creationflags=(0x40 if os.name == 'nt' else 0)).stdout.strip().split('\n')[-1]
            e = float(r.split()[4]); tot += e
            out.write(f'{key} | {e:.3g} | {E11} {E21}\n'); out.flush()
    out.write(f'total {tot:.3g}\n')
