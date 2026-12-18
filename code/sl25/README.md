# SL(2, 5): orbit-matrix checks

Computer checks for [`../../notes/sl25.md`](../../notes/sl25.md). The theorem there is proved by hand; these programs are an independent check and controls.

- `gen.py`: builds SL(2, 5) and writes input files (group table, action on points, line orbits with their stabilisers).
  - `python gen.py types` writes `in_type_0.txt` … `in_type_6.txt`: the 7 combinations of point and line orbit types for n = 20 (no hand elimination used).
  - `python gen.py n20` writes `in_n20_C.txt` (only the line orbits through C left open) and `in_n20_full.txt`.
  - `python gen.py pg Q` writes `in_pgQ.txt` for SL(2, 5) ≤ SL(2, Q) on PG(2, Q), Q = 5, 9, 11.
  - (The file format was made for a lifting search `osearch`, which is not included: it was not needed.)
- `orbmat_cpsat.py`: the generic orbit-matrix test (OR-Tools CP-SAT). `python orbmat_cpsat.py input [enumerate]`.
- `orbmat.py`: direct enumeration for the type ([20], [20]) of n = 20.
- `pgcheck.py`: independent check in PG(2, q): finds SL(2, 5) in SL(2, q), computes the real orbit matrix from the lines, and the mod-3 relation V Vᵀ. `python pgcheck.py 11 19 29`.
- `mkinput.py`: writes `in_pg19.txt`, `in_pg29.txt` (or any q) from `pgcheck.py`. `python mkinput.py 19 29`.
- `inputs/`: the input files used (n = 20: `in_type_0` … `in_type_6`, `in_n20_C`; controls: `in_pg5`, `in_pg9`, `in_pg11`, `in_pg19`, `in_pg29`).

Requirements: Python 3, `ortools` (tested with 9.15). On Windows the scripts lower their own priority.

## Expected output

n = 20 (each takes a few seconds):
```
python orbmat_cpsat.py inputs/in_type_0.txt enumerate
inputs/in_type_0.txt: point orbits [1, 20, 40, 120, 120, 120], line orbits [1, 20, 40, 120, 120, 120]
status INFEASIBLE orbit matrices 0
```
The same `status INFEASIBLE orbit matrices 0` for `in_type_1` … `in_type_6` and `in_n20_C`.

```
python orbmat.py
0
```

Controls:
```
python orbmat_cpsat.py inputs/in_pg5.txt enumerate
inputs/in_pg5.txt: point orbits [1, 6, 24], line orbits [1, 6, 24]
  sol [[0, 1, 0], [6, 1, 1], [0, 4, 5]]
status OPTIMAL orbit matrices 1

python orbmat_cpsat.py inputs/in_pg9.txt enumerate     -> orbit matrices 2
python orbmat_cpsat.py inputs/in_pg11.txt enumerate    -> orbit matrices 1
python orbmat_cpsat.py inputs/in_pg19.txt enumerate    -> orbit matrices 12
python orbmat_cpsat.py inputs/in_pg29.txt              -> status OPTIMAL (feasible)
```

```
python pgcheck.py 11 19 29
PG(2,11): point orbits [1, 12, 120], ...
  regular point orbits k=1, regular line orbits 1; nonregular line stabilizers [120, 10]
  V V^T mod 3 = [[1]]  n mod 3 = 2
  nonregular contribution mod 3 = [[1]]
PG(2,19): point orbits [1, 20, 120, 120, 120], ...
  regular point orbits k=3, regular line orbits 3; nonregular line stabilizers [120, 6]
  V V^T mod 3 = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]  n mod 3 = 1
  nonregular contribution mod 3 = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
PG(2,29): point orbits [1, 30, 120, 120, 120, 120, 120, 120, 120], ...
  regular point orbits k=7, regular line orbits 7; nonregular line stabilizers [120, 4]
  V V^T mod 3 = 1 on the diagonal, 2 elsewhere   n mod 3 = 2
  nonregular contribution mod 3 = all 1
```
(The last two lines are abbreviated; the program prints the matrices.) The real orbit matrices printed by `pgcheck.py` for PG(2, 5), PG(2, 9), PG(2, 11) are among the solutions found by `orbmat_cpsat.py`.
