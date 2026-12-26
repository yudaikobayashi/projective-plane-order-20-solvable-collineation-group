# No collineation group Z₃ × F₂₁

Programs and logs for Theorem Z in [`../../notes/z3xf21.md`](../../notes/z3xf21.md). A projective plane of order 20 has no collineation group Z₃ × F₂₁ (order 63).

- §4 of the note: the search over the 31 row-0 classes other than class 28 (`zpsi.c`, `logs/`).
- §5–§6: class 28 (a subplane of order 4), by hand plus the enumeration in `subplane/`; the direct search of class 28 in `logs/t28/`.
- §7: the second proof (orbit matrices and a unitary condition), in `orbit_matrices/`.
- `audit/`: programs written separately for the line-by-line check of the note (row 0, expansion of the solutions of problem F, condition T(g) on all of them).

The comments were written in English. Comments that cite "LOG.md section k" or "direct LOG" refer to the working logs, which are not included. The same material is in §1–§6 of the note.

## Build

```
gcc -O2 -o zpsi.exe zpsi.c
cd subplane
gcc -O2 -o famg.exe famg.c        # likewise famg_nosym, famd, fame, famf, critt, zpsi_pre
```

Python 3 with the standard library only. The Python scripts in `subplane/` read their input files from the folder they are run in.

## Search over the row-0 classes (`zpsi.c`)

`zpsi N m f [nodelimit]`, with options set by environment variables. The runs behind the logs used

```
FANO=1 VSYM=1 ZCOL=1 TASKS=k:k ./zpsi.exe 21 4 1     # one row-0 class k (0..31)
```

and `ZX=5` in addition for the second normalisation (`logs/check21_x5_*.txt`). Each class ends with a line `task k nodes … sols …`, and a whole run ends with `done … stages: …`.

| file | content |
|---|---|
| `zpsi.c` | the search (row 0, then six row triples), VSYM, ZCOL, ZX/ZL, SPLIT=k/K/D (split stage 1 at depth D into K pieces), and the experimental options KNUTH, LA, SELFBR, FREE, COV (off by default, not used for the result) |
| `rows0_check.py` | independent enumeration of row 0: 101 partitions, 32 classes, equal as a set to `logs/row0_21.txt` (the 32 classes printed by zpsi) |
| `verify_sol.py` | `verify_sol.py N file m f`: rebuilds each SOL line as a plane and checks that it is a plane, that Z_N and ψ are collineations, and the fixed points of ψ |
| `run28.py`, `run28b.py` | resumable runners for class 28 in 64 pieces (`logs/t28/piece_k.txt`, finished when the file has a `task 28 nodes` line) |
| `logs/full21z_*.txt` | the runs of the 31 classes (class 20 appears twice, from two overlapping runs; both give 0) |
| `logs/check21_x5_*.txt` | the second normalisation ZX = 5 on 20 of the 22 easy classes (0, 1, 10–27) |
| `logs/rerun_31.txt` | the rerun of the 31 classes from the shipped source (`task k nodes … sols …` lines; the times are wall-clock under load) |
| `logs/knuth28.txt` | Knuth estimates for class 28 with 100 choices of (ZX, ZL) |
| `logs/t28/` | the direct search of class 28 in 64 pieces, all finished: 15,479,977,564 nodes in total, 0 solutions |
| `controls/n9.txt` | N = 9 (order 8), `FANO=1 VSYM=1 ZCOL=1 zpsi 9 4 1`: 6 solutions; `verify_sol.py 9 controls/n9.txt 4 1` prints OK for each |
| `controls/n13.txt` | N = 13 (order 12), `zpsi 13 3 5`: 0 solutions, 3990038 nodes |

Provenance. The logs come from executables built from earlier states of `zpsi.c`. Since then the source has only gained options that are off by default (SPLIT, FREE, COV). The shipped source was compiled afresh and rerun on all 31 classes. **The node counts agree with the logs for every class** (`logs/rerun_31.txt`) (for example, class 0 gives 2435778 nodes and class 26 gives 2506452). The controls in `controls/` were made with the shipped source.

## Class 28 (`subplane/`)

| file | content |
|---|---|
| `famg.c` | problem F (the free design: 15 blocks at Q_0, ψ-invariant, all 180 mixed differences once) by exact cover over ψ-orbit representatives, with the multiplier rule (§6 of the note). `famg out PM PR`: first-level options i ≡ PR mod PM |
| `famg_p0..2.txt` | its output in 3 parts: 2554 representatives (lines with `|`), `DONE i` for each of the 16751 first-level options, and `END sols … nodes …` |
| `famg_nosym.c`, `nosym_p0..2.txt` | the same search without the symmetry rule: 30420 solutions |
| `cmpnosym.py` | checks that the symmetry-free solutions equal the multiplier orbits of the 2554 representatives, as sets |
| `famd.c`, `fame.c`, `famd_p*.txt`, `fame_p*.txt` | DLX versions on the first-level options 500–519 (33 solutions, the same as famg) |
| `famf.c`, `naive_*.txt/.out`, `naivem_*.txt/.out`, `expand2.py` | naive fixed-order search without symmetry on 90 branches (idx 0, 1, 500, 700, 3001 and idx ≡ 11, 222, 400 mod 557), compared with the expansion of the representatives |
| `optcount.py` | recounts the 84605 options from the definition |
| `filt.py`, `filt_out.txt` | checks each solution (partition, 180 mixed differences) and condition SX for D' = D and −D: 4 survivors, all with D' = −D |
| `filt2.py`, `filt2_out.txt` | condition T(g) (with and without the X_b condition) for the 4 survivors: 0 spreads for every g ∈ U |
| `unit1.py` | unit test of the SX filter against brute force |
| `expand.py` | without arguments: expands the representatives under the multipliers and writes `raw_all.txt` (all 30420 solutions; not included, regenerated in seconds; it prints "pairwise inequivalent: False" because the 2554 representatives contain repeats, 2554 lines for 2535 classes). With the naive output files as arguments: the comparison for `famf` |
| `critt.c`, `critt_d_0..2.txt` | condition T(g) for all 30420 solutions with D' = D (3 parts of 10140, with the offset as the 7th argument): no solution has T(g) for any g ∈ U; 192 have T(0) |
| `critt_generic.py` | independent counter of transversal spreads: the positive control AG(3, 4) (15168 spreads through a fixed affine line), and agreement with `critt.c` on samples |
| `rawsx.py` | the 24 solutions with a ψ-equivariant S_X for D lie among the 192 with T(0) |
| `sound.py` | turns the 4 survivors into rows of the array of §1 and checks (P), (S) and the ψ relation |
| `zpsi_pre.c`, `pre_0..3.txt` | a copy of `zpsi.c` that places a given stage-1 row first (`PRE=file`): the 4 survivors complete stage 1 and die at stage 2 |

Reproduction:

```
for r in 0 1 2; do ./famg.exe famg_p$r.txt 3 $r; done
python filt.py famg_p*.txt
python filt2.py famg_p*.txt
python expand.py                      # no arguments: writes raw_all.txt (30420 lines)
./critt.exe raw_all.txt 3 6 7 12 14
```

This sequence was rerun from the shipped files. It reproduces `famg_p*.txt` (the same solution and node counts), `filt_out.txt`, `filt2_out.txt` and the totals of `critt_d_*.txt`.

## Audit programs (`audit/`)

| file | content |
|---|---|
| `row0_own.py` | `python row0_own.py ../logs/row0_21.txt`: own enumeration of row 0 (101 partitions, 32 classes, block sizes) and comparison with the 32 rows of zpsi |
| `expand_own.py` | run in `audit/`: checks each of the 2554 representatives in `../subplane/famg_p*.txt` against the definition of problem F, expands them under the 12 multipliers and writes `raw_own.txt` (30420 solutions) |
| `tcheck_own.cpp`, `tcheck_out.txt` | `tcheck_own raw_own.txt`: condition T(g) for every solution and every g ∈ {0} ∪ U, for D' = D and D' = −D, by exact cover. The log is the run in 8 chunks of 3803 solutions |

## Second proof (`orbit_matrices/`)

See `orbit_matrices/README.md`.
