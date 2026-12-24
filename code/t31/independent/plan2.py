# plan2.py LOGS... : which Lemma-A classes are settled (itself or its transpose has stage A = 0 with a finished search)
import sys, glob
cl = {}
for l in open("classes_a.txt"):
    v = l.split(); cl[int(v[0])] = (int(v[3]), l)
done, ab, bad = {}, set(), []
for f in glob.glob("main_*.log") + glob.glob("old/main_*_v3.log") + glob.glob("p2_*.log"):
    for l in open(f):
        v = l.split()
        if not v: continue
        if v[0] == "C":
            done[int(v[1])] = int(v[5])
            if int(v[5]) != 0: bad.append(int(v[1]))
        elif v[0] == "ABORT": ab.add(int(v[1]))
settled = [i for i, (t, _) in cl.items() if done.get(i) == 0 or done.get(t) == 0]
itself = [i for i in cl if done.get(i) == 0]
uns = sorted(i for i in cl if i not in settled)
print("classes", len(cl), "finished itself", len(itself), "settled (itself or transpose)", len(settled), "unsettled", len(uns), "stageA>0", bad)
if len(sys.argv) > 1:   # write the unsettled classes (one per transpose pair) for the next pass
    seen = set(); out = []
    for i in uns:
        t = cl[i][0]
        if t in seen: continue
        seen.add(i); out.append(cl[i][1])
    open(sys.argv[1], "w").write("".join(out)); print("wrote", len(out))
