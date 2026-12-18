# Independent re-computation for order 200

Written from the equations in [`../../../notes/order200.md`](../../../notes/order200.md) (§2–§4), without importing the author's programs in [`..`](..). Exceptions, for comparison only: `prov.py`, `heavy.py` and `cover.py` read the author's `cases()` / `columns()` / `base()` from `../run200.py`; `prov.py` also runs the author's `../rds3.exe`. The search trees differ from the author's (different branching), so the node counts differ.

## Build

```
g++ -O2 -o pstage.exe pstage.cpp
g++ -O2 -o lift.exe lift.cpp
g++ -O2 -o lift_slow.exe lift_slow.cpp
```

Run everything from this folder. For `prov.py`, build `../rds3.exe` first (see [`../README.md`](../README.md)). Python 3, standard library only. On Windows the scripts run their subprocesses at Idle priority; `idle.py out.log cmd args...` runs a command at Idle priority with its output in `out.log`. Some scripts print Greek letters; on Windows set `PYTHONIOENCODING=utf-8`. Generated inputs (`inputs/`, `heavy_in/`, `prov_in/`, `ctl_*.txt`) are not included; the scripts below write them again.

The comments and labels were translated from Japanese for this repository; the numbers in the logs are those of the original runs (the small runs were repeated after the translation, with the same output: `pstage.exe` for Z8, Z4xZ2 (with the same `Elist_rev.txt`) and Q8, `cases_rev.py`, `gen_rev.py` (same `manifest.txt`), `ctl_rev.py`, `cover.py`, `lift.exe` and `lift_slow.exe` on a control input, `lift.exe` on three of the inputs, and `prov.py` on the 42 lightest lines, all 42 matching).

## Steps

| step | command | output | time |
|---|---|---|---|
| §3: P-orbit stage, all (W₁, W₂, V₁, V₂) | `./pstage.exe Z8`, `./pstage.exe Z4xZ2 Elist_rev.txt`, `./pstage.exe Q8` | `pstage_*.log`: Z8 0 (1 combination); **Q8 0 for all 81 combinations**; Z4xZ2 65536 (`Elist_rev.txt`, equal as a set to the author's `../Elist200_Z4xZ2.txt`) | under a minute |
| §4: classification of the group cases | `python cases_rev.py` | `cases_rev.log`, `classes.json`: Z5²: 1512 triples (φ, U₁, U₂), **16 classes** under all of GL(2, 5) × Aut(S) × sheet swap; Z25: **4 classes**; the author's 24 + 4 cases cover all 16 + 4 classes | seconds |
| §4: column representatives and inputs | `python gen_rev.py` | `gen_rev.log`, `manifest.txt`, `inputs/*.txt`: 6656 columns, **287 inputs**; every symmetry generator is checked to preserve the set of columns | under a minute |
| §4: exhaustive search | `python run_rev.py` | `run_rev.log`: 287 lines, all `solutions 0` (**contradiction in every case**); nodes 2,078,551,053 (2.08 × 10⁹) in total, largest 305,890,666 (3.1 × 10⁸) | about 36 CPU minutes (6 in parallel) |
| the author's heaviest inputs | `python heavy.py [jobs]` | `heavy.log`: the 10 lines of `../run200.log` with > 10⁸ nodes, group and N_i rebuilt here, searched with `lift.exe`: all `solutions 0`; nodes 2.0 × 10⁸ to 1.42 × 10⁹ | hours |
| coverage of the author's representatives | `python cover.py` | `cover.log`: for each of the author's 28 cases, every orbit of columns under the symmetries checked here contains a column the author searched: **all covered** | about 2 minutes |
| provenance of `run200.log` | `python prov.py 1e10` | `prov.log`, `prov.out`: all 361 lines recomputed from the corrected `../run200.py` with `../rds3.exe`: **361/361 identical** (solutions and node counts), 0 mismatches | hours |
| controls | `python ctl_rev.py` | `ctl_rev.log` | seconds |

`run_rev.py` and `heavy.py` are resumable (they skip the lines already in their logs). `prov.py limit [names...]` recomputes the lines of `../run200.log` with at most `limit` nodes (and the named ones). `extra_keys.txt` lists 37 line names of `../run200.log` (2.0 × 10⁶ to 1.1 × 10⁹ nodes) that were given to `prov.py` as extra arguments in one of the provenance runs.

`lift.exe file [limit]`: input `g k`, the g × g multiplication table, N₁, N₂ (k elements each), `Q`, the map G → {0, …, Q − 1}, E₁ and E₂ (Q numbers each). It searches D₁, D₂ (sets of representatives of the left cosets of N₁, N₂ with image counts E₁, E₂ and 1 ∈ D₁) such that the differences d⁻¹x within a sheet are distinct and outside N_i (and not involutions), and the differences across the sheets are distinct. Output: `solutions s nodes x` and the first solution. `lift.cpp` updates the forbidden sets incrementally; `lift_slow.cpp` rebuilds them at every node (simpler); on the control input q = 16, f = id, quotient of order 16 both give `solutions 786432 nodes 12250185` (`t1.log`, `t2.log`).

## Controls (`ctl_rev.py`)

In the affine part of PG(2, q), q = 4, 8, 16, G_f = {(x, y) ↦ (x + f(d) y + b, y + d)} with f = id, the squaring map (non-abelian for q = 8, 16) or 0, and H = {d ∈ V} for an additive subgroup V of index 2: H has 2 point orbits and 2 orbits on the lines not through c, with N₁ = N₂.
- f = id and squaring: the four equations of §2 hold in Z[H] (including non-abelian H), and `lift.exe` finds solutions for the images in every quotient tried (orders 64 down to 4).
- f = 0 (not regular on lines): the four equations fail, and `lift.exe` finds no solutions, as expected.
