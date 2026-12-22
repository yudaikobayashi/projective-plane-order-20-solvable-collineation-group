# Theorem 48: programs

Programs for [`../../notes/order48.md`](../../notes/order48.md) (no (Z₄ × Z₄) ⋊ Z₃). The independent re-computation is in [`independent/`](independent/).

C++: `g++ -O2 -std=c++17`. Python 3 (NumPy for `py_compat.py`). Rust: `rustc -O`. The numbers in the logs are those of the original runs.

## Program 1 (C++)

| file | content |
|---|---|
| `a4std.cpp` | `a4std real first last`: the 5,836 row representatives, and for those in the range the rows 2 to 5 (resumable, `a4std_<first>_<last>.ck`); `a4std plant seed`: plant control |
| `run_a4std.ps1` | the two ranges started first (Idle priority) |
| `a4std_0_2918.log`, `a4std_4113_4974.log`, `a4std_4974_5836.log` | output; the last line `FINAL range … rows5(solutions)=0` |
| `a4std_2918_5836.ck` | the range 2918 … 4112 was stopped at 4113 and the rest split in two; the last line of this file (`4113 3232 0 0 0 …`: representative, rows 2, 3, 4, 5, nodes) is its record |
| `row1_list.txt` | the 5,836 row representatives |
| `check_rows.py`, `check_rows.log` | the number of rows (5,458,492,800) in Python |

## independent/ (Program 2, Rust)

Written after deriving the model again, without reading the files above.

| file | content |
|---|---|
| `rk48.rs` | `rk48 test` (invariance of E_u under the symmetries), `rk48 reps n`, `rk48 search n threads chunk`, `rk48 check 16 pg16_array.txt`, `rk48 plant …`; n = 20 or 16 |
| `reps_20.txt`, `reps_16.txt` | row representatives (2,953 and 35) |
| `out20/`, `out16/` | per-chunk records of the search (resumable) |
| `search20.log` | n = 20: 14,615 compatible rows, 156 pairs, no triple |
| `plant20.log` | plant control, 30 of 30 |
| `pg16_control.py`, `pg16_array.txt` | the array of PG(2, 16) computed from the plane, and the check of the model's equations on it |
| `py_compat.py`, `py_compat.log` | NumPy brute force for 4 representatives, same counts as Rust |
