# run std1.exe ext on the real first t rows of PG(2,8), PG(2,16); the real row t+1 must be among the rows found
import subprocess, itertools, os, sys
S4 = list(itertools.permutations(range(4)))
def rowset(nums, B, h):   # set of the 4 class functions of a row
    return frozenset(tuple(S4[x][i] for x in nums) for i in range(4))
allok = True
for name, B, lam in (("pg8", 4, 2), ("pg16", 8, 4), ("pg16b", 8, 4)):
    for seed in (1, 2):
        h = 2; np_ = B*h
        base = "ctrl_%s_s%d" % (name, seed)
        full = list(map(int, open(base + ".full").read().split()))[1:]
        tmax = min(B-1, 32 // (h*3)); t0 = 1 if B == 4 else 3
        for ext in (".log", ".sol", ".fcount"):
            if os.path.exists(base + "_out" + ext): os.remove(base + "_out" + ext)
        subprocess.run(["./std1.exe", "ext", str(h), str(B), str(lam), base + ".rows", str(t0-1), str(tmax), base + "_out"], check=True, stdout=subprocess.DEVNULL)
        sols = {}
        for ln in open(base + "_out.sol"):
            v = list(map(int, ln.split())); t = v[0]
            assert v[1:1+(t-1)*np_] == full[:(t-1)*np_]
            sols.setdefault(t, set()).add(rowset(v[1+(t-1)*np_:], B, h))
        logs = [l.strip() for l in open(base + "_out.log") if l.startswith("item")]
        for t in range(t0, tmax+1):
            real = rowset(full[t*np_:(t+1)*np_], B, h)
            ok = real in sols.get(t+1, set())
            allok &= ok
            print(base, "rows given", t, "|", logs[t-t0], "| real next row found:", ok)
print("ALL OK" if allok else "FAILED")
