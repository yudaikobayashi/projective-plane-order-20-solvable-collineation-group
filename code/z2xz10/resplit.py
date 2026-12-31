# resplit.py OLD NEW NP : copy the finished class lines of OLD/part*.log (any number of parts)
# into NEW/part{i % NP}.log, so that the run can continue with NP parts. OLD is left untouched.
import sys, os, re
old, new, np = sys.argv[1], sys.argv[2], int(sys.argv[3])
os.makedirs(new, exist_ok=False)
head = None; lines = [[] for _ in range(np)]; ext = [[] for _ in range(np)]; seen = set(); p = 0
while os.path.exists(f"{old}/part{p}.log"):
    with open(f"{old}/part{p}.log", "rb") as f:
        for raw in f:
            if not raw.endswith(b"\n"): break
            l = raw[:-1].decode()
            if l.startswith("# G="):
                h = re.sub(r" part=\d+ nparts=\d+$", "", l); assert head in (None, h); head = h
            elif l.startswith("C ") and l.endswith(" ok"):
                i = int(l.split()[1]); assert i not in seen; seen.add(i); lines[i % np].append((i, l))
    if os.path.exists(f"{old}/ext{p}.txt"):
        for l in open(f"{old}/ext{p}.txt"):
            i = int(l.split()[1]); ext[i % np].append((i, l))
    assert not os.path.exists(f"{old}/COMPLETE{p}.txt")
    p += 1
for q in range(np):
    lines[q].sort(); ext[q].sort()
    with open(f"{new}/part{q}.log", "w", newline="\n") as f:
        f.write(f"{head} part={q} nparts={np}\n")
        f.write(f"# copied from {p} parts by resplit.py\n")
        for _, l in lines[q]: f.write(l + "\n")
    with open(f"{new}/ext{q}.txt", "w", newline="\n") as f:
        for _, l in ext[q]: f.write(l)
print(f"old parts {p} classes {len(seen)} ext {sum(map(len, ext))} -> {np} parts")
