# Second proof of Theorem Z: orbit matrices and a unitary condition

Programs and logs for §7 of [`../../../notes/z3xf21.md`](../../../notes/z3xf21.md). S = F × ⟨z⟩ with F = F₂₁ and z central of order 3. The programs call the level of F "N level" and the last stage "Phi level" or "K3".

| stage | files |
|---|---|
| S-level matrices | `enum.c` (`enum 20` prints `orbmat_n20_raw.txt`; `mkorbmat20.py` rewrites it as `orbmat_n20.txt`: 41 rows, `idx a0 | C | W | A`); `sstage_own.py` (separate enumeration with a complete normal form: 29 classes, the same set as the 41 rows) |
| F-level matrices | `z3sym20.py` (by rows; `logs/z3sym20_1_0.log` has one `SOLUTION` line per matrix, 784 in all); `colfirst20.py` (by columns, equations generated from the incidence table with sympy; `logs/colfirst20_done.txt`); `symcheck20.py` (the equations imposed are exactly the orbit identities of the table) |
| unitary condition | `pipeline20.py` + `k3x5.c` (213 classes of F-level matrices; `logs/pipe20_*`); `k3v.py` (all 784; `logs/k3v_all_chunk*.log`, input `k3v_all_in.txt`, runner `run_k3v_all.sh`); controls `mkcontrol20.py`, `control20_*`, `logs/control20*` |
| F level and unitary condition again | `nphi_own.cpp` (one program for both stages, written from the note; `nphi_own control` runs planted controls; `nphi_own orbmat_n20.txt lo hi out.txt` treats the S-level matrices lo..hi−1). `logs/nphi_out.txt`: one line `N cand … lift 0/1` per F-level matrix and one line `DONE cand k … nmat … lifts …` per S-level matrix. `cmp_own.py` compares its matrices with those of `z3sym20.py` as sets |

`idle.py`, `idlev.py`, `run_idle.py` only lower the process priority (Windows). The programs `enum.c`, `k3x5.c`, `k3v.py` were written for the plane of order 26 (group of order 81) and take the order as a parameter.

Build: `gcc -O2 -o enum enum.c`, `gcc -O2 -o k3x5 k3x5.c`, `g++ -O2 -std=c++17 -o nphi_own nphi_own.cpp`. Python 3 with sympy for `symcheck20.py` and `colfirst20.py`.

Results: 41 S-level matrices (29 classes); 784 F-level matrices; none has a solution of the unitary condition.

The Python programs read and write their logs in the folder they are in (numpy is needed as well). The shipped logs are in `logs/`; copy a log next to the programs to compare or to resume (for example `cmp_own.py` reads `nphi_out.txt` and `z3sym20_1_0.log` from the current folder).
