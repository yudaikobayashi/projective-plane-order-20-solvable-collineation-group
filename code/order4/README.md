# Order 4, order 80 and order 100: programs

Programs for [`../../notes/order4.md`](../../notes/order4.md): the control for Lemma B, the searches of Theorem 80 (no {2, 5}-subgroup of order 80) and of Proposition 100a. The independent re-computations are in [`independent/`](independent/).

Python 3 with NumPy (`psutil` optional: the long scripts lower their priority to Idle with it; `independent/gen_rows.py` and `c6_*.py` require it). C++: `g++ -O2`.

The comments were written in English; the numbers in the logs are those of the original runs.

## Files

| file | content |
|---|---|
| `ctl_lemmab.py` | control for Lemma B in PG(2, 16) (r = n/4 = 4 even): u = A ∘ (x ↦ x⁴) has order 4, u² is an elation, u fixes 4 points of ℓ ∖ {C}, and the bookkeeping of the proof (b takes each value of Z₄ once for each pair of line orbits) holds; output `ctl_lemmab.log` |
| `row80.py` | §5 of the note (order 80, a_τ = 4): transversals of Ω in S, rows (5 cells) with the row condition, all rows compatible with each row 1 (meet in the middle), the largest set of mutually compatible rows. `python row80.py Z4xZ4`, `python row80.py Z4:Z4` |
| `row80_z4xz4.log`, `row80_z4sz4.log` | output: Z4xZ4 at most 3 mutually compatible rows (5 needed); Z4:Z4 0 row classes |
| `row80_check.py` | compares the list of rows compatible with a row 1 from `row80.py` with a naive count on 4 first rows, 2 of them random (`python row80_check.py Z4xZ4`); output `row80_check.log` (rerun for this repository after converting the rows to tuples before sorting, which a later NumPy version required) |
| `rows_a0.cpp` | §6 (order 80, a_τ = 0): lists the partitions {D₁, …, D₅} of Q (D20 or Z2xZ10) with Σ D_j⁻¹D_j = 16 + 4Q. `rows_a0.exe D20 rows_a0_d20.txt`, `rows_a0.exe Z2xZ10 rows_a0_z2xz10.txt` (the second file, 214080 lines and 6.7 MB, is not included) |
| `rows_a0_d20.txt` | the 1600 rows for D20 (5 bit masks per line; element r^k s^e is bit k + 10e) |
| `a0search.py` | §6: orbit representatives of row 1 under translations and Aut Q, and the test of row 1 against every row and every bijection of blocks. `python a0search.py D20`, `python a0search.py Z2xZ10` |
| `a0search_z2xz10.log`, `a0search_d20.log` | output: Z2xZ10 214080 rows, 450 orbits; D20 1600 rows, 3 orbits; for every row 1 no compatible row |
| `a0check.py` | a naive check of `a0search.py` for D20: every row as row 1 against every row and bijection, in plain Python (`python a0check.py D20`); output `a0check_d20.log` |
| `row100.py`, `row100.log` | §7 (order 100, S = Z₂², an elation subgroup): 4 × 4 array of transversals of Ω̄ in H̄ = Z2xZ10; at most 2 mutually compatible rows (4 needed) |

## independent/

Written separately from the programs above (own group tables, own enumeration and own symmetry reduction).

| file | content |
|---|---|
| `grp.py` | the groups Z4xZ4, Z4:Z4, Z2xZ10, D20 and their automorphisms |
| `gen_rows.py` | §5 and §7: the transversals, the exact number of valid rows (for Z4:Z4 it is 0; for Z4xZ4 33,034,338,304), the classes of row 1, and the input `in_<group>.txt` for `rowsearch.cpp`; outputs `gen_rows_<group>.log` |
| `rowsearch.cpp` | for each row 1, all compatible rows (meet in the middle), reduced by right translations, and the maximum clique of the compatibility graph. `rowsearch.exe in_z4xz4.txt h` with h = 2 or 1 (two ways of splitting the row) |
| `out_z4xz4.log`, `out_z4xz4_h1.log` | §5, Z4xZ4: compatible rows 0 to 43088 per row 1, at most 3 mutually compatible rows; the same with both splits |
| `out_z2xz10.log`, `out_z2xz10_h1.log` | §7: 20 classes of row 1, compatible rows 40 to 1920, at most 2 mutually compatible rows |
| `c6e_d20.cpp`, `c6f_d20.cpp` | §6, D20: enumeration block by block (with and without reduction by Aut), outputs `d20_partitions_reduced.txt` (26), `d20_partitions_reduced_noaut.txt` (960), logs `out_c6e.log`, `out_c6f.log` |
| `c6_closure.py` | closes the reduced list under translations and Aut; writes `d20_partitions.txt` (1600 rows); output `c6_closure.log` |
| `c6_pairs.py` | size types, orbits, and the pair test for `d20_partitions.txt`; output `c6_pairs.log` |
| `pairq20.cpp` | §6, both groups, a third implementation: own enumeration of the rows, orbit representatives as rows minimal under all x ↦ b φ(x) a, and the pair test over all rows and all bijections of blocks. `pairq20.exe D20`, `pairq20.exe Z2xZ10`; with a second argument it reads the rows from a file (5 masks per line) instead of enumerating them, after checking each one. Outputs `pairq20_d20.log` (own enumeration: 1600 rows, 3 orbits, 7758 blockwise-disjoint matchings, 0 compatible), `pairq20_z2xz10_fromlist.log` (the 214080 rows of `rows_a0.exe`, each re-checked: 450 orbits, 134,224,680 matchings, 0 compatible) and `pairq20_z2xz10_enum.log` (own enumeration of the Z2xZ10 rows in 8 parts, `PQ_WK=8 PQ_WID=0..7 pairq20.exe Z2xZ10`; the union equals the list of `rows_a0.exe`) |
