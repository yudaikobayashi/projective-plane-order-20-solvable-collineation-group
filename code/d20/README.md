# Theorem D20: programs

Programs and logs for [`../../notes/d20.md`](../../notes/d20.md): there is no (D₂₀, 20, 1)-difference matrix with 20 rows over **D₂₀, the dihedral group of order 20**. The files in this folder are Program 1 (C++); the independent re-computation (Program 2, Rust) is in [`independent/`](independent/).

The logs are those of the original runs; only file names and paths were changed for the repository (all file names are lower case here), and the logs with one line per class were compressed. `account.py` reads the compressed logs directly.

## Formats

- *Groups* (`groups/*.txt`): the order n, the multiplication table (element 0 is the identity), the number of automorphisms, and the automorphisms as permutations. In `groups/d20.txt` the element k (0 ≤ k ≤ 9) is r^k and 10 + k is r^k s. Made by `groups.py` (Python 3, no packages); `python groups.py` also writes the groups that are not included, among them `z2x2x2x2.txt` (0.8 MB).
- *Representatives* (`*.reps`): 32 bytes per class: θ(0), …, θ(19) as bytes (θ(0), …, θ(n − 1) for smaller n), zeros, and at offset 28 the number stab(θ) (32 bit, little endian). The records are in lexicographic order; the number of a class is its position, from 0.
- `d20.reps` (1,471,625 records, 47 MB) is **not included**. It is written by `orth reps` (below), and its SHA-256 is `90ed266b6a377233922e6956a1c1c68e6681a99e666327be34f5e9e31ff0b83a`.

## Program 1

Compile with `g++ -O3 -march=native -static -o name.exe name.cpp` (GCC; `windows.h` is used for the Idle priority, the lock file and the STOP file).

| file | content |
|---|---|
| `orth.cpp` | Stage 1: `NTH=2 P1DIR=p1_d20 orth.exe reps groups/d20.txt d20.reps` lists all normalised orthomorphisms and keeps the lexicographic minimum of every class (create the folder `p1_d20` first; finished tasks are skipped after a restart). About 1.4 hours on 2 threads. Also `orth.exe nbr <group> <reps> [start end]`: the full neighbourhood of a representative in Orth(G), with edges, triangles and the largest clique (`ORDER=2`: exact cover; `PERREP=file`: one line `class stab neighbours edges triangles omega nodes` per class) |
| `logs/d20_phase1.log` | output of stage 1: 7,043,328,000 orthomorphisms, 1,471,625 classes |
| `repcheck.cpp`, `logs/repcheck.txt` | `repcheck.exe groups/d20.txt d20.reps`: check of the list of classes that does not use `orth.cpp` (operations on the three rows directly); 2 minutes |
| `dprod.cpp` | Stage 2, the search of §4–§5 of the note. `dprod.exe run <group> <reps> <outdir> <part> <nparts>` runs the classes i ≡ part mod nparts (resumable); `status <outdir>` prints the totals; `list <group> <reps> i0 i1 step` prints one line per class; `column <group> <reps> <class> <x>` counts all rows through the 17 free cells of the column x |
| `start.ps1`, `status.ps1` | start (or resume) the 4 processes of the full run, and show the progress. The run has 2.18 · 10¹² nodes |
| `logs/part0.log.gz` … `part3.log.gz` | **the full run, one line per class**: `C class 4th-rows 5th-rows largest-number-of-rows nodes complete(0/1) ok`. The run was interrupted once and resumed (`# start` lines) |
| `logs/ext0.txt` … `ext3.txt` | the 20 classes with 5 rows, with the number of rows found at each step |
| `account.py`, `account.log` | `python account.py`: the table of §5 of the note from the compressed logs of all three runs, and the comparison of Program 1 with run B of Program 2, class by class (half a minute) |
| `cellcover.cpp` | the first version of the search, written before `dprod.cpp`; used for the controls |
| `brute.cpp` | brute force without symmetry for small groups: orthomorphisms, edges, triangles, clique number of Orth(G) |
| `five_rows.py`, `five_rows.log` | the (D₂₀, 5, 1)-difference matrix of §8 of the note, checked from the definition |
| `logs/d20_stab4_cpu.txt`, `.log`, `d20_stab4_idx.txt` | full neighbourhoods (`orth nbr`) of the 371 classes with stab(θ) ≥ 4; line k of the first file is the class in line k of `d20_stab4_idx.txt`; the largest clique containing θ has 3 elements for 22 classes and 2 for 349 |

### Controls (`ctl/`)

| file | content |
|---|---|
| `small_compare.txt` | `brute.exe` and `orth.exe nbr` for 13 groups of order 4 to 12: equal |
| `cellcover_z13.txt`, `cellcover_z2x2x2x2.txt` | `cellcover.exe refute` for all classes of Z₁₃ and Z₂⁴; 3 and 30 classes are COMPLETE |
| `z13_nbr.txt`, `z2x2x2x2_nbr.txt` | `orth.exe nbr` for the same classes; ω = 11 and ω = 14 for exactly the same 3 and 30 classes |
| `dprod_z11.txt`, `dprod_z13.txt`, `dprod_z3x3.txt`, `dprod_z2x2x2x2.txt`, `dprod_z2x6.txt`, `dprod_d12.txt` | `dprod.exe list` for all classes: 2, 3, 4, 30, 0, 0 classes are COMPLETE |
| `cellcover_ref_d20_h0.txt`, `_h1.txt`, `_h2.txt` | `cellcover.exe` for 10, 20, 20 classes of D₂₀ (h2 uses another choice of cells) |
| `dprod_d20_h0.d1`, `dprod_d20_h1.d1` | `STOPAT=1 dprod.exe list` for the classes of h0 and h1: the same numbers in every column. `dprod_d20_h1.d0`: the branching rule of the full run (`STOPAT=0`): the same rows, fewer nodes |
| `dprod_d20_tail.d0` | the last 20 classes (large stabilisers) |
| `dprod_d20_column.txt`, `d20rep_ref.txt`, `d20big2_ref.txt` | the number of neighbours of θ, summed over the 17 cells of a column (`dprod.exe column`) and listed directly (`orth.exe nbr`; `d20big2_ref.txt` has the classes 1471619 and 1471624): 452, 272, 4480 for the classes 0, 2, 1471624 |

### A quick test

```
python groups.py
g++ -O3 -march=native -static -o orth.exe orth.cpp
g++ -O3 -march=native -static -o dprod.exe dprod.cpp
./orth.exe reps groups/z13.txt z13.reps
./dprod.exe list groups/z13.txt z13.reps 0 117 1
```

gives 79,259 orthomorphisms in 117 classes; the classes 62, 114 and 116 are COMPLETE.
