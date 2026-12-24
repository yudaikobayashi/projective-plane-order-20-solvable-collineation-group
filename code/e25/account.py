# coverage of the ext2 runs: every item of every rows file must have exactly one log line (or more, equal)
import glob, re, collections
files = {"v2": "rows1_n20_v2.txt", "v4": "rows1_n20_v4.txt", "v5": "rows1_n20_v5.txt", "rest": "rows1_n20_rest.txt"}
tot = collections.Counter(); allrows = {}
for tag, fn in files.items():
    rows = open(fn).read().splitlines(); n = len(rows); seen = {}
    for lg in glob.glob("e2_%s_*.log" % tag):
        for l in open(lg):
            if l.startswith("item"):
                p = l.split(); i = int(p[1]); val = tuple(int(x.split("=")[1]) for x in p[2:])
                assert seen.get(i, val) == val; seen[i] = val
    missing = [i for i in range(n) if i not in seen]
    print(tag, "items", n, "covered", len(seen), "missing", len(missing))
    for i, val in seen.items():
        if rows[i] in allrows: assert allrows[rows[i]] == val
        allrows[rows[i]] = val
allset = set(open("rows1_n20_all.txt").read().splitlines())
print("distinct rows 1 tested:", len(allrows), "of", len(allset), "| all tested:", set(allrows) == allset)
v = list(allrows.values())
print("rows 1 with a class f0:", sum(1 for x in v if x[0] > 0), " with a self-ok f0:", sum(1 for x in v if x[1] > 0), " with g>0:", sum(1 for x in v if x[2] > 0), " with a row 2:", sum(1 for x in v if x[3] > 0))
print("total rows 2 (4-sets of classes, over distinct rows 1):", sum(x[3] for x in v), " distribution of rows= :", sorted(collections.Counter(x[3] for x in v).items()))
print("sum f0:", sum(x[0] for x in v), " max f0:", max(x[0] for x in v))
