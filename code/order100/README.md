# Proposition 100b: programs

Programs for [`../../notes/order100.md`](../../notes/order100.md) (order 100, Sylow 2-subgroup Z₄, an elation subgroup of order 5). The independent re-computation is in [`independent/`](independent/).

Python 3 with NumPy (`psutil`: the scripts lower their priority to Idle with it). C++: `g++ -O2 -std=c++17`.

The numbers in the logs are those of the original runs.

## Program 1 (decomposition (A) of the note)

| file | content |
|---|---|
| `m100b.py` | H̄ = Z20 or Dic5, Ω̄ = ⟨z⟩; cells (transversals of Ω̄, 1024, in 52 classes); rows F = T₁ + T₂ up to symmetry (172 classes for Z20, 509 for Dic5); signings G = T₁ − T₂ with F⁻¹G = 0, G⁻¹G = 40 |
| `m100c.py` | for each row F in a range: the signings G, all rows F′ with F′⁻¹F′ = 40 + 20(H̄ − Ω̄) and F⁻¹F′ = 20H̄, the signings G′, and the last equation G⁻¹G′ = 0. `python m100c.py Z20 lo hi` |
| `m100c_z20_a.log` … `m100c_z20_p.log` | output for Z20, split into ranges (some ranges ran twice, with the same results). Together they cover all 172 classes: 8 classes have no signing, the other 164 have 0 solutions (F, G, F′, G′) |

## independent/ (Program 2, decomposition (B))

Written after deriving the model again, without reading the files above.

| file | content |
|---|---|
| `mkgroups.py` | group tables built as matrix groups (`g_z20.txt`, `g_dic5.txt`), and the controls PG(2, 4) and PG(2, 8): the array T_ij computed from the plane (`g_pg4.txt`, `g_pg8.txt`) |
| `rkg.cpp` | `rkg groupfile outprefix [full\|konly\|noCross\|naive] [nthreads]`: the quadruples (A, B, C, D) on K and their classes (`r_*_kreps.txt`), the lifts of each row by meeting in the middle, compatible pairs of rows, 4-cliques, and a full re-check of every 4-clique. Resumable (`*_done.txt`) |
| `r_z20_full_done.txt`, `r_z20_pairs_done.txt` | Z20: 2 classes, 0 solutions; compatible rows 1–2: 144, 3–4: 144, between the pairs: 0 |
| `r_z20_noCross_done.txt`, `r_z20_naive_done.txt`, `r_z20_sample_done.txt` | without the equations between the pairs; meeting in the middle against a naive search; 200 random quadruples without the symmetry reduction |
| `r_dic5_kreps.txt`, `r_dic5_full.stderr` | Dic5: no pair (A, B) on K = D10 |
| `pg4_full_done.txt`, `pg8_full_done.txt`, `r_pg4_*`, `r_pg8_*` | controls: 4 solutions for PG(2, 4), 16 for PG(2, 8) |
| `fftcheck.py`, `fftcheck.log` | Z20 with NumPy and FFT, all 2²⁰ lifts: 3072 lifts per row, 576 pairs within each pair of rows, 0 between them |
| `fclasses.py` | recounts 52 cell classes and the 172 / 509 row classes of Program 1 from the own group tables |
| `d10.py` | the ±1 pairs (α, β) with α\*α + β\*β = 20: 0 on D10, 6400 on Z10 |
| `z5.py` | the values \|x(ζ)\|² of the ±1 vectors of length 5 (4 for sum ±3, 6 ± 2√5 for sum ±1) |
