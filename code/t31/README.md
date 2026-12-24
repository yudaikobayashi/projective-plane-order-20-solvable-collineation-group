# Theorem T31: programs

Programs and logs for [`../../notes/t31.md`](../../notes/t31.md) (no collineation group Z₅² of type (3, 1)). The files in this folder are Program 1 (first author); the independent re-computation (Program 2) is in [`independent/`](independent/).

The numbers in the logs are those of the original runs. `rows1_a1.txt.gz` was compressed for the repository (`gunzip -k rows1_a1.txt.gz` before use).

**Formats.** A point of n₀ is the integer 5r + x (class r = 0..3, x ∈ Z₅). A walk is 5 points G(0), …, G(4). An S block is 4 walks, 20 integers. A *seed line* is `c1 c2 c3 | 20 integers [| …]`: the twists of the three M blocks (0 0 0 for type (3, 1)) and the S block; anything after a second `|` is ignored. A canonical form (`classes.txt`, `d00x_classes.txt`, output of `canon2`) is 20 integers. In `independent/classes.txt` a line is `number  LemmaA(0/1)  disconnected(0/1)  number-of-the-transpose  20 integers`.

## Program 1 (C++ and Python)

The C++ programs compile with `g++ -O2 -o name name.cpp` (GCC; they use `__builtin_popcountll`, and include `windows.h` only to set Idle priority: remove that line and the `SetPriorityClass` call elsewhere). Python 3, no packages.

### The classes of S blocks (§5.1 of the note)

| file | content |
|---|---|
| `d00.cpp`, `d00.log`, `d00_sol.txt` | `d00 d00_sol.txt`: the S block as 5 bijections with x-labels; 540 states of the bijections, 26 pass the count conditions, 29,016 labelled blocks (one per line of `d00_sol.txt`: the four bijections as indices 0..23 in the order of `std::next_permutation`, then the 16 labels). A few seconds. `d00.log` is the output of a repeat run made for this repository; `d00_sol.txt` of the repeat run is identical to that of the original run. |
| `d00_to_seeds.py` | `d00_sol.txt` → seed lines (`seeds31.txt`, not included: 29,016 lines) |
| `canon2.cpp` | `canon2 in.txt out.txt`: the canonical form of the S block of every seed line (minimum over the 1920 relabellings, with the translations of classes and walks fixed along a spanning tree) |
| `classes.txt` | the 3,178 classes: the distinct lines of `canon2 seeds31.txt` |
| `d00x.py`, `d00x.out` | the second enumeration, by walks of the form (a, a, b, c, b): 6,680 walks up to translation, 4 orbit representatives, 1,473,520 quadruples, 155,536 normal forms (written to `d00x_nf.txt`, 9 MB, not included) |
| `d00x_classes.txt` | the 5,692 classes: the distinct lines of `canon2 d00x_nf.txt` |

### Completion (§5.2)

| file | content |
|---|---|
| `frow2.cpp`, `frow3.cpp`, `frow4.cpp` | the completion search (stage A: exact cover of the 120 items by 12 walks up to translation and rotation; stage B: blocks and translations). `frow4 seeds.txt prefix start end 0 [M R]` runs the seed lines start..end−1 and appends one line per seed to `prefix.log` (resumable) and the completions to `prefix.sol`; the argument `0` switches off the optional pruning by sizes (it was off in all runs: `ms -1` in the logs); `M R` runs only the root branches with index ≡ R mod M. `frow2` is the same search without these options, `frow3` without the root split. Log line: `seed i cand (number of candidates) nodes … stageA (solutions of stage A) full (completions)`. |
| `frow.cpp` | the first version of the search (walks not reduced by translation); it did not finish a single seed and is included only because the other files refer to its header for the conditions |
| `seeds_alive.txt`, `run31/a0.log` … `a5.log`, `run31/s1.log`, `done_first.txt` | first lot: `seeds_alive.txt` is an earlier list of 4,061 seeds (S blocks of the 2,370 classes that are not block-diagonal, reduced by a coarser equivalence), 6 runs of `frow2` on the ranges 0.., 677.., 1354.., 2031.., 2708.., 3385..; they were stopped after 173 seeds (125 classes). `done_first.txt`: the classes done in the first lot with the node count of one run, 126 lines. **The last line of `done_first.txt` is a class whose seeds (numbers 1 and 3 of `seeds_alive.txt`) were run separately; the log of that run was not kept, only this summary line (4,270,212 nodes, no solution).** The class is its own transpose. For this repository seed 1 was run again (`frow4 seeds_alive.txt run31/s1 1 2 0`): `run31/s1.log`, 3,928 candidates, 12,999,858 nodes, no solution of stage A. It is class 11 of `independent/classes.txt` (3,928 candidates, 12,999,881 nodes, no solution, `independent/main_00.log`). |
| `work31.txt`, `run31b/*.log`, `run31c/s*.log` | second lot: 1,732 seeds, one for each class or transpose pair of the 2,370 classes not covered by the first lot. `frow3` in 12 ranges of 145 seeds (`w0` … `w11`); slow ranges were stopped and their remaining seeds re-run in smaller ranges (`w*b`, `w*c`, `w*bc`, `x*`) or one seed per process (`run31c/s<seed>_0.log`). Seeds 800 and 874 were split into 8 parts at the root (`s800_0` … `s800_7`, `s874_0` … `s874_7`). |
| `workdead.txt`, `run31d/*.log`, `dead_sample.txt`, `run31c/dead_*.log` | third lot: the 808 block-diagonal classes, all of them (`d*`, `d*c`, `d*cc`, `e*`), and before that a sample of 40 |
| `account.py`, `account.log` | the accounting: `python account.py prep`, `canon2 acc_in.txt acc_out.txt`, `python account.py check`. Every seed of `work31.txt`, `workdead.txt`, `dead_sample.txt` has a finished search (all parts for the split seeds) with stage A = 0; the 174 seeds of the first lot (with `s1.log`) as well; 2,754 finished searches, 5.30 · 10⁹ nodes. All 3,178 classes are settled by these logs (the class or its transpose finished with stage A = 0; 2,666 classes themselves). Without `run31/s1.log` the count is 3,177: the one class above would rest on its summary line. It also checks: `classes.txt` = the classes of `d00x_classes.txt` without a walk in one class = the classes with Lemma A flag 1 of `independent/classes.txt`; the classes of `workdead.txt` = the 808 block-diagonal classes; the transpose map and the flags of `independent/classes.txt`; and that the two programs have the same number of candidates for every class in both sets of logs (2,666 classes; between 1,632 and 4,824 candidates). The intermediate files `acc_in.txt`, `acc_out.txt` are not included. |
| `sizes_ind.py`, `states26.txt`, `sizes_ind.out` | the size equation N Nᵀ = 20 I + 20 J for the 26 states of `d00.cpp` (`states26.txt`: the four bijections of each state), for the block (`rows`) and its transpose (`cols`): the number of multisets of 12 columns for the M blocks and of their splittings into three blocks. 10 states have none; they are the states of the 808 block-diagonal classes. Pure Python, slow. Not used for the theorem. |

No `.sol` file of the three lots has any content (no completion); the empty files are not included.

### Controls (§6)

| file | content |
|---|---|
| `rows1_a1.txt.gz` | the rows 1 over H = Z₅ × Z₁₀ for an orbit with a_U = 1 (model HQ of [`../../notes/order50.md`](../../notes/order50.md)): the output of `python hq_rows1.py 1` in [`../order50/`](../order50/), 21,280 lines. The rows 2 are in `../order50/row2_a1_all.sol` (`SOL n …`: n is the 1-based line number of the row 1). |
| `conv50.py`, `ctrl50_walks.txt` | `python conv50.py`: the 960 two-row arrays as fat rows (`twists | 16 walks`, S block first), with the check of (PO), (S), (M), (I); all 960 pass with one sign convention of the twists, 320 with the other |
| `ctrl3.txt`, `c2.log`, `c2.sol` | three lines of `ctrl50_walks.txt` with twists 0 0 4; `frow2 ctrl3.txt c2` was run on the first two: 1 solution of stage A, 1 completion each |
| `ctrl4.txt`, `run31c/ctrl4_0.log/.sol` … `ctrl4_4.log/.sol` | five lines with twists 4 0 0, 0 4 1, 0 4 2, 0 4 3, 0 4 0; `frow4`: 2, 4, 1, 1, 1 completions |
| `ctrl_check.py`, `ctrl_check.log` | re-checks the completions in the `.sol` files from the definition and compares them with the known rows: the known row is among the completions in all 7 cases (twice for 0 4 1, where the known row is found with two block orders) |

### Reproduction

```
g++ -O2 -o d00 d00.cpp;  g++ -O2 -o canon2 canon2.cpp;  g++ -O2 -o frow4 frow4.cpp
d00 d00_sol.txt
python d00_to_seeds.py                    # seeds31.txt
canon2 seeds31.txt c2_all.txt             # sort -u c2_all.txt = classes.txt (3,178 lines)
frow4 work31.txt out 0 1732 0             # about 3.3e9 nodes; in parts: frow4 work31.txt out_k start end 0
frow4 workdead.txt outd 0 808 0           # about 1.8e9 nodes
python account.py prep;  canon2 acc_in.txt acc_out.txt;  python account.py check
```

To run every class directly instead, make seed lines from `classes.txt` (`0 0 0 | ` in front of each line). The searches of the original run took about 3.5 CPU seconds for a typical seed (median 5.7 · 10⁵ nodes, largest 4.8 · 10⁷).

## independent/ (Program 2, Rust and Python)

Written from the statement and a summary of the method only, without reading the programs above. The conditions were derived again (§7 of the note).

`t31r/` builds with `cargo build --release` (no dependencies). The scripts call the binary `t31r_v9.exe` in this folder: the release build copied here, built with `RUSTFLAGS="-C target-cpu=native"`. The logs were produced by successive builds of this source (the trial logs `test_*.log` and `old/` by earlier ones); the node counts did not change between builds.

| file | content |
|---|---|
| `t31r/src/main.rs` | `t31r d00 OUT`: all S blocks in normal form and their classes (`classes.txt`); `t31r mass classes.txt`: the sum of the orbit sizes; `t31r run CLASSES START END LOG FLAGS STEP [LIMIT]`: stage A for the lines of CLASSES whose class number is in START..END (every STEP-th), with dancing links and stage B (`A`), with bit sets (`X`, the mode of the main run), or stages A and B together (`B`); LIMIT = node limit; `t31r ctrl ROWS1 SOLS N OUT`: the controls. Log lines: `C class cand … A (solutions of stage A) nodes … t (seconds)`; `ABORT …` for a search stopped by the node limit; `END` at the end of a file. |
| `d00.out`, `d00.err`, `classes.txt`, `classes_a.txt` | 1,291,128 blocks, 5,692 classes, 3,178 with Lemma A (`classes_a.txt`), 808 of them disconnected (block-diagonal), 2,126 self-transpose; the transpose of every class is in the list. `d00.err` is the progress output. |
| `mass.out` | the sum over the classes of the numbers of normal forms: 1,291,128 |
| `chunk_00.txt` … `chunk_15.txt`, `worker.ps1`, `main_00.log` … `main_15.log`, `old/main_*_v3.log` | first pass: the 3,178 classes in 16 lists (00–11: the self-transpose classes and the smaller number of each transpose pair; 12–15: the others). Node limit 3 · 10⁶, except for the first classes of some lists, which an earlier build ran without limit. `old/`: 15 classes done by a trial run. |
| `p2a.txt`, `p2_a.log` | a pass with limit 3 · 10⁷ that was stopped after one class |
| `run3.ps1`, `run3.log`, `plan2.py`, `p3.txt`, `p3_0.txt` … `p3_3.txt`, `p2_b0.log` … `p2_b3.log`, `p4.txt`, `p4_0.txt` … `p4_3.txt`, `p2_c0.log` … `p2_c3.log` | the rest: `run3.ps1` finishes the first pass, then runs the classes still unsettled (one of each transpose pair; `plan2.py` writes the list) with limit 3 · 10⁷ (367 classes, `p3*`, `p2_b*`), then without limit (16 classes, `p4*`, `p2_c*`). `python plan2.py` prints the state: `classes 3178 finished itself 3107 settled (itself or transpose) 3178 unsettled 0 stageA>0 []` (last lines of `run3.log`). 3,107 finished searches, 5.55 · 10⁹ nodes, largest 48,205,154. |
| `test_a.log`, `test_b.log`, `test_x.log`, `test_y.log` | trial runs on the classes 700, 1400, 2100, 2800: dancing links (`A`), stages A and B together (`B`), bit sets (`X`, `Y`); the node counts of `A`, `X`, `Y` are identical |
| `ctrl2.txt`, `ctrl2.out` | `t31r ctrl ../rows1_a1.txt ../../order50/row2_a1_all.sol 6 ctrl2.txt`: all 960 known fat rows pass (S), (M), (PO), (I) with the twist sign −1 (320 with +1); for one S block of each of the 6 combinations of type and twists, the number of candidates, of solutions of stage A, of completions, how many of them equal the known row, and the same for the mode `B` |
| `sat31.py`, `sat_31.log`, `sat_sample.txt`, `sat_ctrlfix.log`, `sat_ctrlfix1.log` | the SAT formulation (PySAT with CaDiCaL): `python sat31.py classes sat_sample.txt …` gives UNSAT for the first 8 classes of `sat_sample.txt` (the ninth was stopped); `ctrlfix` logs: the 6 controls with 2 or 1 of the M blocks of the known row given, all SAT |

Empty `.err` and `.out` files are not included.
