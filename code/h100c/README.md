# Theorem H100c: programs

Programs for [`../../notes/h100c.md`](../../notes/h100c.md) (order 100, Sylow 2-subgroup Z₄: no half array). The independent re-computation is in [`independent/`](independent/).

C++: `g++ -O2 -std=c++17` (uses `unsigned __int128`). Python 3. Rust: `rustc -O`. The numbers in the logs are those of the original runs.

## Program 1 (over Q = H/⟨z⟩)

| file | content |
|---|---|
| `half.cpp` | `half E α β u_a u_b tag` (Q = Z₅² ⋊ Z₂ with A = diag(α, β), U = ⟨(u_a, u_b)⟩) or `half C ε tag` (Q = Z₂₅ ⋊ Z₂, x ↦ εx, U = 5Z₂₅). Lists the rows 1 and searches row 2 for each; writes `half_<tag>.sol` |
| `run_half.ps1` | the commands for the cases `inv`, `dicuc`, `dicui`, `dicw`, `z50`, `d50`; the case `i` is `half E 1 1 1 0 i` (re-run: the same log and `.sol`) |
| `half_<tag>.log`, `half_<tag>.sol` | output: rows 1 and half arrays (none). Tags: `i` Z₅ × Z₂₀, `inv` Z₅² ⋊ Z₄ (−I), `dicuc` / `dicui` / `dicw` Z₅ × Dic₅ (U central / inverted / other), `z50` Z₁₀₀, `d50` Dic₂₅ |
| `mkplant.py`, `halfp.cpp`, `half_plant*.sol` | plant control: `halfp.cpp` is `half.cpp` with the targets replaced by the sums of a random array; it finds the planted array (5 of 5) |
| `verify_half.py`, `verify_<tag>.log` | `python verify_half.py <same arguments>`: reads `half_<tag>.sol`, re-checks the row equation of every row 1, searches row 2 again in another order. `verify_z50.log` is the log of a run still in progress |

## independent/ (Program 2, over H)

Written after deriving the model again, without reading the files above.

| file | content |
|---|---|
| `gen_groups.py` | the 10 groups of order 100 with Sylow 2-subgroup Z₄, Aut(H), the subgroups W of order 10 containing all involutions up to Aut(H); writes `cases/*.txt` and `cases/groups_summary.txt` |
| `half2.rs` | `half2 <casefile> <outprefix> [threads] [dump\|rows]`: rows 1 (relative difference families of H relative to W), row 2 as an exact cover; resumable per chunk |
| `run_all.sh`, `out/*.result` | the 9 cases: 0 half arrays each |
| `run_checks.sh`, `checks_summary.txt`, `rowsdump/*.result`, `*.aut`, `*.xcheck` | the list of rows 1 (`rows` mode; the lists themselves are not included, they are rebuilt by `half2 ... rows`), `autcheck.py` (closed under Aut(H)_W), `xcheck.py` (row 2 solved again in Python) |
| `ctrl.py`, `ctrl_naive4.py`, `cases/ctrl_pg*.txt`, `ctrl*/` | controls PG(2, 4) and PG(2, 8): the array computed from the plane (`*.true`), the solutions of `half2` (`*.sols`), and the naive search for PG(2, 4) |
