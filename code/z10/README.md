# Theorem Z10: programs

Programs for [`../../notes/z10.md`](../../notes/z10.md) (no collineation group Z₁₀ × Z₁₀). The independent re-computation is in [`independent/`](independent/).

C: `gcc -O2`. C++: `g++ -O2 -std=c++17` (the programs in `independent/` set their own priority to Idle on Windows). Python 3 for `rows25.py`.

The numbers in the logs are those of the original runs.

## Files

| file | content |
|---|---|
| `arr25.c` | the model over Q = Z₅²: cells are transversals of the row subgroup. `arr25 rows` lists the normalised rows 1 for U₁ = ⟨(0,1)⟩ (36,310,000) and their 59 classes, one line `t1 t2 t3 t4` per class (cell indices 0..3124). `arr25 pair k t1 t2 t3 t4` lists the rows 2 over the subgroup k compatible with a row 1. `arr25 full t1 t2 t3 t4` lists the candidates over all 6 subgroups and tests all pairs (and triples). With the environment variable `ARR25_ALL=1` it prints every 4-row array (lines `FOUR ROWS: …`) |
| `rows25.py` | a second count of the normalised rows (36,310,000) |
| `full_all.log`, `part_a.log` … `part_e.log` | output of `arr25 full` for the 59 classes (classes 1–26, then 26–59; class 26 twice, with the same result) |
| `all_results.log` | the same results collected into one file: 56 classes with at most 2 rows, and the classes 27, 50, 59 with 4-row arrays |
| `colcheck.c` | reads the 4-row arrays printed with `ARR25_ALL=1`, rebuilds each array and tests the row conditions again, the column (dual) conditions and {Wⱼ} = {Uᵢ}. Written separately from `arr25.c`. The three files of arrays (125,000, 3,750,000 and 625,000 arrays; about 380 MB) are not included; run `ARR25_ALL=1 arr25 full …` for the classes 27, 50, 59 to make them. Result: all row conditions hold, all column conditions fail |

## independent/

Written after re-deriving the model, without reading the files above (only the numbers in the note were used, and only for comparison afterwards).

| file | content |
|---|---|
| `z10.h` | Q = Z₅², the 6 subgroups, the maps Q → Q/K ≅ Z₅, transversals |
| `rows.cpp` | normalised rows 1 counted by two splits ({1,3}/{2,4} and 3+1) and a direct test, and their orbits under the symmetries: output `rows.out`, `classes.txt` (59 classes with orbit sizes) |
| `cand.cpp` | Method 1: for each class, all rows 2 over every subgroup (split {1,3}/{2,4}, tests through the 6 quotients Q/K), all compatible pairs, all 4-row arrays and their column conditions, and the transposes as a control. `cand nthreads [lo hi]`; results `res/cNNN.txt` (resumable: a class whose file ends in DONE is skipped), summary `cand_all.out` |
| `colw.out` | `COLW=1 cand …`: among the candidates of Method 1, those for which every column has a subgroup Wⱼ with both cells transversals of it and the multiset {Wⱼ} is not of type (4). Last number on each line: 0 in every class (the candidates that admit only type (4) are not counted; type (4) has no 4-row array by Method 1) |
| `m2.cpp` | Method 2: one arrangement for each type (3,1), (2,2), (2,1,1), (1,1,1,1) (PGL(2,5) is 3-transitive on the 6 subgroups), cells transversals of both the row and the column subgroup. `m2 type nthreads`; output `m2_31.txt`, `m2_22.txt`, `m2_211.txt`, `m2_1111.txt`: no row 1 has a compatible row 2. `m2ctl_50.out`, `m2ctl_59.out`: the enumeration without the column restriction, compared with Method 1 |
| `ctl.cpp` | controls: brute force over 3 cells with a table look-up for the fourth (`ctl_c1.out`, `ctl_c27.out`), and the action of a random symmetry on the candidate numbers (`ctl_c27sym.out`) |

## independent-rust/

A third program, written after a third re-derivation of the model, without reading `arr25.c`, `rows25.py`, `colcheck.c` or `independent/`. Rust (standard library only): `rustc -O --edition 2021 z10-v2.rs`.

| file | content |
|---|---|
| `z10-v2.rs` | `z10-v2 DIR [threads]`: counts the normalised rows 1 for all 6 subgroups (36,310,000 each), their 59 classes (matched to the numbering of `../rows-u0.txt`), and for each class all rows 2 (meet in the middle on the columns {1, 4}/{2, 3}), the compatible pairs, the 4-row arrays, the 5-row sets and the column conditions of every 4-row array. Writes `DIR/results.tsv` (resumable) and `DIR/run.log` |
| `results.tsv` | one line per class: class, orbit size, candidates per subgroup, candidates, compatible pairs, 4-row arrays up to row translations, 5-row sets, arrays satisfying the column conditions, the least number of failing column conditions, the types of the arrays |
| `run.log`, `stdout.txt` | output of the run (2026-12-23, 4 threads, about 2 minutes) |
| `compare.py` | compares `results.tsv` with `../all_results.log`: all 59 classes agree |

`rows-u0.txt`: output of `arr25 rows`: the 59 classes of row 1 (`CLASS k orbit size rep t1 t2 t3 t4`).
