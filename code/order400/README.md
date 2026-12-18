# No collineation group of order 400

Programs for Theorem 12 in [`../../notes/order400.md`](../../notes/order400.md): a projective plane of order 20 has no collineation group of order 400. The hand part reduces this to a relative difference set D in H = P ⋊ S (|P| = 25, |S| = 16) with D⁻¹D = 20 + H − N, N the stabiliser (order 20) of a line through the fixed point.

## Build

```
g++ -O2 -o rdsdfs.exe rdsdfs.cpp
gcc -O2 -o independent/rdsrev.exe independent/rdsrev.c
gcc -O2 -o independent/eenum.exe  independent/eenum.c
```

The scripts call `./rdsdfs.exe` and `./rdsrev.exe` by these names (also on Linux), relative to the folder they are run from. Python 3 with numpy (`rds400.py`, `rds400c.py`). Some scripts print Greek letters; on Windows set `PYTHONIOENCODING=utf-8`. On Windows `rds400d.py` and `runall.py` lower their priority to Idle. The comments and labels were translated from Japanese for this repository; the numbers in the logs are those of the original runs (the small runs were repeated after the translation, with the same output).

## First computation (this folder)

| step | command | output | time |
|---|---|---|---|
| §3: E on S/P for the 6 groups S (normal W) | `python rds400.py` | `rds400.log`: only Z4xZ4 with W = Ω₁ has solutions (2048) | seconds |
| §3: the Z4xZ4 case again, classes up to translation | `python rds400c.py` | `Elist.txt` (128 lines) | seconds |
| §4: number of cases | `python rds400d.py count` | `cases (group x N): 22  (group, N, E): 396` | seconds |
| §4: exhaustive search | `python rds400d.py run` | `rds400d.log`: 396 lines, all `solutions 0`; nodes 907,487,295 in total | about 2 hours, one core |
| tree size estimate (Knuth) | `python rds400d.py est` | one line per (H, N) | — |
| control: type (b) groups of PG(2, q) | `python ctl_rds.py` | `ctl_rds.log` | seconds |
| control: abelian groups | `python rdsgen.py`, then `./rdsdfs.exe rds_in/c_Z5xZ5.txt 0` etc. | `rdsgen.log` | seconds |

`rds400d.py run` is resumable: it skips the cases already in `rds400d.log`. It writes its inputs to `rds_in/`.

`rdsdfs.exe file [limit] [probes]`: input `g n`, the n elements of N, the g × g multiplication table, and optionally `Q k`, a map from H to k classes (here H → S) and the quotas E. Output: `solutions s nodes x`. With a third argument it prints a Knuth estimate of the tree size instead.

## Independent re-computation (`independent/`)

Written without using the programs above. Run from `independent/`.

| step | command | output | time |
|---|---|---|---|
| the 7 groups of order 16 | `python grp16.py` | `grp16.log`, `S_*.txt` | seconds |
| §3 without the assumptions on W | `for g in Z16 Z4xZ4 Z8xZ2 Z4sZ4 M16 Q16 Z2xQ8; do ./eenum.exe S_$g.txt Esol_$g.txt; done` | `eenum.log`: Z4xZ4 2048 (one W), others 0; `Esol_Z4xZ4.txt` | about 3 s per group |
| §4: cases, without diagonalisation | `python cases.py` | `cases.log`, `cases.json`: 22 pairs, 396 triples | about 1.5 minutes |
| §4: exhaustive search | `python runall.py` (threads: `WORKERS`, default 14) | `runall.log`: 396 lines, all `solutions 0`; nodes 298,872,575 in total | about 25 minutes on 14 cores |
| controls | `python ctl.py`, `python ctl2.py` | `ctl.log`, `ctl2.log` | seconds |

`runall.py` is resumable (it skips the cases in `runall.log`); it writes temporary inputs to `in/` and deletes them. `cases.py` reads `Esol_Z4xZ4.txt` (written by `eenum.exe`, included here).

`rdsrev.exe file [limit]`: input `g`, the g × g table, `nN` and the elements of N, `k` and the map H → {0, …, k−1}, the quotas E, and the element r₀ put in D. Set `ALLSOL=1` to print every solution.
