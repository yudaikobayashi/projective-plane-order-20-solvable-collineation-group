# Theorem F42: programs

Programs for [`../../notes/f42.md`](../../notes/f42.md) (no F₄₂ = Z₇ ⋊ Z₆). The independent re-computation is in [`independent/`](independent/).

C++: `g++ -O2 -std=c++17`. Python 3 (pysat for the SAT model). Rust: `rustc -O`. The numbers in the logs are those of the original runs.

## Program 1 (C++)

| file | content |
|---|---|
| `f42.cpp` | the search for p = 7: `f42 all`, `f42 enum D` (states after D ψ-orbits), `f42 task file idx` (continue from one state); `NOVSYM=1` turns off value symmetry |
| `f42g.cpp` | general version `f42g p mu e m labA mode …` (modes `all`, `enum D file`, `task file idx startOrbit`, `verify file`); env `ORD` (filling order), `NOVSYM`, `NOVSYMA`, `NOVSYMB`, `STOPD` |
| `enum1.txt`, `g_enum1.txt`, `ord1_enum1.txt` | the 229 states after one ψ-orbit (from `f42`, `f42g`, `f42g` with ORD=1; the same states) |
| `run_f42.py`, `f42_tasks.log` | the 229 tasks of `f42` (Idle priority, resumable); every line `sols 0` |
| `run_g.py`, `ord1_tasks.log` | the same with `f42g`, ORD=1 |
| `enum2.txt.gz` | the 27,272 states after two ψ-orbits (input of `geo`) |
| `geo.cpp`, `run_geo.ps1`, `geo_0.log`, `geo_1.log` | geometric check on bitsets of the 399 points (`geo file from to`, one line per state): 27,272 lines, `sols 0` in every line |
| `pgctl.py`, `pg8.txt`, `pg32.txt` | the arrays of PG(2, 8) with Z₉ ⋊ Z₆ and PG(2, 32) with Z₁₁ ⋊ Z₁₀ (controls) |
| `orbsize.py` | sums of orbit sizes for the check of the value symmetry |

## independent/ (Program 2: SAT and Rust)

Written from the statement and a summary of the method, without reading the files above.

| file | content |
|---|---|
| `model.py` | the CNF of the whole 19 × 20 array (conditions (1)–(5)) and a direct checker |
| `run20.py`, `done_stage1.txt` | the 76 cubes for the κ-fixed row m: 61 UNSAT, 15 equivalent survivors |
| `sat_reps.py`, `sat_reps.out`, `sat_reps_done.txt` | the 229 representatives of the first orbit, each with the whole CNF: all UNSAT |
| `clique.rs` | the clique search (`search`, `search2`, `plant`, `count1`; usage at the top of the file) |
| `search2_20.out`, `reps_20_m114.txt`, `done2_20_m114.txt` | m = (1, 1, 4): 70,158,960 candidates, 229 representatives, 0 configurations |
| `search2_20_m1110.out`, `reps_20_m1110.txt`, `done2_20_m1110.txt` | the same for m = (1, 1, 10) |
| `count1_20.out`, `count1_20_v3.out` | recount of two sub-cases of the candidates by a fail-first search |
| `pgctl.py`, `pg8_*`, `pg32_*` | arrays of the real planes PG(2, 8) and PG(2, 32) |
| `satctl.py`, `satctl.out`, `clique8*.out`, `clique32_plant*.out` | controls |
| `relax20.py`, `diag*.py` | relaxed models (satisfiable) and small diagnostics |
