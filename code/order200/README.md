# No collineation group of order 200

Programs for Theorem 12.5 in [`../../notes/order200.md`](../../notes/order200.md): a projective plane of order 20 has no {2, 5}-subgroup of collineations of order 200. The hand part (§1–§2 of the note) gives G = P ⋊ S (|P| = 25, |S| = 8), two regular point orbits O₁, O₂ off l and two regular line orbits not through c, and sets D_ij = {g : g x_i ∈ L_j} (10 elements each, a set of representatives of the left cosets of N_i, the stabiliser of the line c x_i) satisfying four equations in Z[G]. The programs here
1. solve the images of the four equations in Z[S] (the P-orbit stage, §3 of the note): only S ≅ Z₄ × Z₂ survives;
2. for S ≅ Z₄ × Z₂, search exhaustively for one line orbit (D₁₁, D₂₁), constrained by the images (E₁₁, E₂₁), in all group cases up to symmetry (§4): **contradiction in every case**.

The independent re-computation is in [`independent/`](independent/).

## Build

```
g++ -O2 -o rds2.exe rds2.cpp
g++ -O2 -o rds3.exe rds3.cpp
```

The scripts call `./rds2.exe` and `./rds3.exe` by these names (also on Linux), relative to the folder they are run from. Python 3; `e200.py` (the CP-SAT variant, not used for the result) needs OR-Tools, the other scripts only the standard library. `ctl_rds2.py` and `ctl_rds3.py` import `rdsgen.py` from [`../order400/`](../order400/). Some scripts print Greek letters; on Windows set `PYTHONIOENCODING=utf-8`. On Windows the long-running scripts lower their priority to Idle. The scripts write their inputs to `rds_in/` (created when needed, not included).

The comments and labels were translated from Japanese for this repository; the numbers in the logs are those of the original runs (the small runs were repeated after the translation, with the same output: `e200b.py Z8 Z4xZ2`, `ctl_rds2.py`, `ctl_rds3.py`; `chk200.py` and `run200.py count` were run after the translation and their output is `chk200.log` and `run200_count.log`).

## Files

| file | content |
|---|---|
| `e200.py` | the three groups S of order 8 (`GR`: Z8, Z4xZ2, Q8) and a CP-SAT model of the P-orbit stage (not used for the result) |
| `e200b.py` | the P-orbit stage: all solutions E_ij ∈ N[S] (coefficients 0..5, sum 10) of the images of the four equations, by hash joins on autocorrelations; W₁ = W₂ = W, V₁ = V₂ = V |
| `Elist200_Z4xZ2.txt` | the 65536 solutions for S = Z4xZ2 (one line: E₁₁, E₁₂, E₂₁, E₂₂, 8 numbers each) |
| `gen200.py` | the groups for S = Z4xZ2 and the input format (imported by `run200.py`); run directly, it estimates tree sizes on 3 random E per group (`gen200.log`, exploratory) |
| `run200.py` | the group cases (`cases()`, 28), the column representatives (`columns()`, 361 in total) and the search driver |
| `rds2.cpp`, `rds3.cpp` | the depth-first search for (D₁₁, D₂₁); `rds3` is a faster version with the same search tree |
| `chk200.py` | checks of `run200.py`: the 28 multiplication tables are groups (associativity on 3000 random triples, the map to S is a homomorphism), each N_i is a subgroup of order 20 containing Ω(S), every symmetry generator preserves the set of 6656 columns |
| `est200.py` | Knuth estimates of the tree sizes of the inputs not yet in `run200.log` |
| `ctl_rds2.py`, `ctl_rds3.py` | controls on PG(2, q) |

## The computation

| step | command | output | time |
|---|---|---|---|
| §3: P-orbit stage for S = Z8, Z4xZ2, Q8 | `python e200b.py Z8 Z4xZ2 Q8` (`python e200b.py Z4xZ2 dump` writes `Elist200_Z4xZ2.txt`) | `e200b.log`, `e200b_Q8.log`: Z8 0 solutions; Z4xZ2 (W = W′ = Ω(S)) **65536** solutions; Q8 0 | about 2 minutes for Z8 and Z4xZ2; Q8 longer |
| §4: number of cases | `python run200.py count` | `run200_count.log`: 28 group cases, 361 inputs | seconds |
| §4: exhaustive search | `python run200.py run` | `run200.log`: 361 lines, all `solutions 0`; nodes 10,637,401,902 (1.06 × 10¹⁰) in total, largest 1,205,600,501 | one core at a time, Idle (not timed) |
| tree size estimate (Knuth) | `python est200.py` | `est200.log` (280 inputs, total estimate 8.69 × 10⁹) | — |
| checks of the case list | `python chk200.py` | `chk200.log`: total 0 (no generator leaves the set of columns) | under a minute |
| controls | `python ctl_rds2.py`, `python ctl_rds3.py` | `ctl_rds2.log`, `ctl_rds3.log` (identical) | seconds |

`run200.py run` is resumable: it skips the lines already in `run200.log`. `run200.out` is the console output of the last session of the run.

**The Q8 log is truncated.** `e200b_Q8.log` stops after 4 of the 9 pairs (W, W′) (all 4 with 0 solutions), and `e200b.py` only tries W₁ = W₂, V₁ = V₂. The complete P-orbit stage for Q8, all 81 combinations (W₁, W₂, V₁, V₂), with 0 solutions in every case, is in [`independent/pstage_Q8.log`](independent/pstage_Q8.log). `e200b.log` also ends at the start of the Q8 part.

`rds2.exe file limit [probes]` / `rds3.exe file limit [probes]`: input `g |N|`, the g × g multiplication table, N₀ and N₁ (20 elements each), `q` and the map G → {0, …, q − 1} (here G → S), the number nl of line orbits (here 1), and the quotas E for each (line orbit, sheet). It assumes 1 ∈ D₁₁ (the inputs are normalised so that E₁₁(1) > 0). Output: `solutions s nodes x`. With a third argument it prints a Knuth estimate of the tree size of the first line orbit instead.

**Controls** (`ctl_rds2.py`, `ctl_rds3.py`). In PG(2, q), q = 4, 8, 16, the group G_f = {(x, y) ↦ (x + f(d) y + b, y + d)} (f an additive bijection of GF(q)) fixes the flag ((1 : 0 : 0), z = 0) and is regular off the line and on the lines not through the point; its subgroups {d ∈ D₀} of index 2 have the same shape as G here (2 point orbits, N₁ = N₂ = {d = 0}). The search finds solutions in every case, abelian and non-abelian; for f = 0 (not regular on lines) it finds none, as expected.

## History of the computation

- The first version of `run200.py` built the action of S on Z₅² with lambdas that referred to the loop variables l1, l2 (late binding), so all Z₅² cases used the action of the last loop value. This was noticed because the node counts disagreed with the Knuth estimates. The lambdas were fixed with default arguments, and all Z₅² cases were re-run. (`rds400d.py` of [`../order400/`](../order400/) has no such problem; its node counts agree with the estimates.)
- Midway, `rds2.exe` was replaced by `rds3.exe` (about 2× faster). The search tree is the same: the same node count (1,135,241) on the same input; identical control output (`ctl_rds2.log`, `ctl_rds3.log`); and two isomorphic cases (U = (1,0),(1,0) with `rds2`, U = (1,1),(1,1) with `rds3`) give the same node counts column by column (e.g. C1: 44,196,556).
- `run200.log` has no time stamps, so its lines do not show which program made them. The independent check makes this irrelevant: all 361 lines of `run200.log` were recomputed from the inputs of the corrected `run200.py` with `rds3.exe` ([`independent/prov.py`](independent/prov.py), [`independent/prov.log`](independent/prov.log)), and **all 361 lines agree** (solutions and node counts). So every line of the final log is the result of the corrected program.
