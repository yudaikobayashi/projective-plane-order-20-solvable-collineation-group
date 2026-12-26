# compares the F-level matrices of nphi_own (nphi_out.txt) with those of z3sym20 (z3sym20_1_0.log), as sets
import re,sys
def norm(l):
    m=re.match(r'\S+ cand (\d+) a0 (\d+) kappa (.*) eta (.*) rows (.*?)( lift \d+)?$',l.strip())
    d=lambda t: ''.join(re.findall(r'\d',t))
    return (int(m[1]),int(m[2]),d(m[3]),d(m[4]),' '.join(m[5].split()))
mine=[norm(l) for l in open('nphi_out.txt') if l.startswith('N ')]
theirs=[norm(l) for l in open('z3sym20_1_0.log') if l.startswith('SOLUTION')]
done=[l.split() for l in open('nphi_out.txt') if l.startswith('DONE')]
print('nphi_own: matrices',len(mine),'distinct',len(set(mine)),'S-matrices done',len(done),
      'nmat sum',sum(int(x[6]) for x in done),'lifts',sum(int(x[8]) for x in done),
      'lift flags nonzero',sum(1 for l in open('nphi_out.txt') if l.startswith('N ') and not l.rstrip().endswith('lift 0')))
print('z3sym20: matrices',len(theirs),'distinct',len(set(theirs)))
print('same set',set(mine)==set(theirs))
