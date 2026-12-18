# enumerate orbit matrices for the n=20 SL(2,5) case ([20],[20]); see NOTES sec 1
import itertools
sols=[]
for om in range(2,21,3):            # omega = 2 + 3k (Fano points + rho-orbits)
  rest=20-om
  if rest%3: continue
  R=rest//3                         # sum_j r_j
  for rs in itertools.combinations_with_replacement(range(R+1),3):
    if sum(rs)!=R: continue
    if 3*sum(r*(r-1) for r in rs)+om*(om-1)!=38: continue
    # Omega* line: 1 + om + sum r'_i = 21, r'_i multiples of 3
    for rp in itertools.product(range(0,21,3),repeat=3):
      if om+sum(rp)!=20: continue
      # x_ij: for each i, sum_j x_ij = 20 - rp_i/3 ; for each j: r_j + sum_i x_ij = 20
      rows=[]
      for i in range(3):
        tgt=20-rp[i]//3
        rows.append([v for v in itertools.product(range(tgt+1),repeat=3) if sum(v)==tgt and sum(a*(a-1) for a in v)+rp[i]*(rp[i]-1)//3==114])
      for x0 in rows[0]:
        for x1 in rows[1]:
          for x2 in rows[2]:
            x=[x0,x1,x2]
            if any(rs[j]+sum(x[i][j] for i in range(3))!=20 for j in range(3)): continue
            ok=True
            for i in range(3):
              for k in range(i+1,3):
                if sum(x[i][j]*x[k][j] for j in range(3))*3+rp[i]*rp[k]!=114*3: ok=False
              if sum(x[i][j]*rs[j] for j in range(3))*3+rp[i]*om!=38*3: ok=False
            if ok: sols.append((om,rp,rs,x))
print(len(sols))
for s in sols: print(s)
