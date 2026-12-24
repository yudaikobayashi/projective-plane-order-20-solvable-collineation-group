# Theorem E25: programs

Programs and logs for [`../../notes/e25.md`](../../notes/e25.md) (no subgroup of order 25 containing an elation; no collineation of order 25). The files in this folder are Program 1; the independent re-computation (Program 2) is in [`independent/`](independent/).

The numbers in the logs are those of the original runs. Files ending in `.gz` were compressed for the repository (`gunzip -k file.gz` before use). `log.md` and `summary.md` (and `independent/log.md`) are the working records of the two authors, in Japanese.

**Array format.** A permutation of S₄ is an index 0..23 in lexicographic order of `itertools.permutations(range(4))`. A row is 4 blocks × h entries s_b(0), …, s_b(h − 1); an array of t rows is the t rows one after another. Program 1 writes `t` first; Program 2 writes only the entries (and `item` first in `.sol` files).

## Program 1 (C++ and Python)

`std1.cpp` compiles with `g++ -O2 -std=c++17 std1.cpp -o std1` (it includes `windows.h` only to set Idle priority; remove that line and the `SetPriorityClass` call elsewhere). Python 3 with numpy.

| file | content |
|---|---|
| `std1.cpp` | `std1 rows1 h lam out [v0lo v0hi]`: all rows 1 up to symmetry (B = 4), optionally only the part with the first key component in [v0lo, v0hi]; `std1 ext h B lam rowsfile start end prefix`: all new point-class functions f and all new rows for the arrays in lines start..end−1 of rowsfile; `std1 ext2 …` (same arguments): the faster version used for n = 20 (f₀ with f(0) = 0, then the functions differing from f₀ everywhere). Output `prefix.log` (one line per item, resumable), `prefix.sol` (the extended arrays). The three binaries of the original run (`std1`, `std1b`, `std1c`) were successive builds of this source. |
| `rows1_n20.log`, `rows1_n20.txt.gz` | `std1 rows1 5 5 rows1_n20.txt` in one process: 68,329,620,000 normalised rows 1, 50,483 classes, sum of orbit sizes MATCH |
| `rows1_n20_v0.log` … `rows1_n20_v5.log`, `rows1_n20_v*.txt[.gz]`, `rows1_n20_v*.txt.orb` | the same split into 6 parts by the first key component (`v0lo = v0hi = 0..5`). The per-part "MISMATCH" lines are expected: a class can be generated from several parts, so only the totals of the parts (sum 68,329,620,000) and the union of the classes are meaningful. The parts v0 and v1 have no classes (empty `.txt`, not included). `.orb` lists the orbit size of each class. |
| `rows1_n20_all.txt.gz` | the union of the parts (the same 50,483 classes as `rows1_n20.txt`, in another order); `rows1_n20_rest.txt` = the classes not in v2, v4, v5 |
| `run_ext2.sh` | starts `std1b ext2 5 4 5 file s e e2_<tag>_<s>_<e>` in n parts |
| `e2_<tag>_<start>_<end>.log/.out/.sol` | row 2 for the files v2, v4, v5, rest. Each `.log` line: `item i f0=… f0self=… g=… rows=…` (functions with f(0) = 0, those with the self-condition, partners, rows 2). Three slow v4 runs (`e2_v4_0_3787`, `e2_v4_3787_7574`, `e2_v4_18935_22722`) were stopped and their remaining items re-run in smaller ranges (`e2_v4_3450_3535` etc.); coverage is checked item by item by `account.py`. Empty `.sol` (no row 2) and empty `.out` files (stopped runs) are not included. |
| `account.py`, `account.log` | coverage of all e2 runs (every item of every file has a log line) and the totals: 50,483 rows 1 tested, 50,477 with an f₀, 15,079 with a self-compatible f₀, 109 with a row 2, 4,315 two-row arrays |
| `r2_all.rows` | the 4,315 two-row arrays (input of row 3) |
| `e3_<start>_<end>.log/.out`, `e3_summary.txt` | row 3 for all 4,315 arrays: f0 = 0 for 4,235, f0 = 1 for 80, f0self = 0 and rows = 0 for all; no `.sol` output |
| `chk_rows1.py`, `chk_n8.py` | rows 1 counted from the definition (all u) for small h: `python chk_rows1.py h lam` |
| `chk_ext.py`, `chk_ext.log` | self-conditions of all rows 1 and f₀ counts of a random sample, numpy: `python chk_ext.py rowsfile logprefix nsample seed` |
| `chk_rows2.py`, `chk_rows2.log` | number of rows 2 for a sample of rows 1 |
| `chk_r3.py`, `chk_r3_lib.py`, `chk_r3.log`, `chk_r3b.py`, `chk_r3b.log`, `r2_sample80.rows` | (E) and the row 3 candidates for 80 random two-row arrays, compared with the e3 logs: `python chk_r3.py r2_sample80.rows`, `python chk_r3b.py r2_all.rows r2_sample80.rows` |
| `chk_canon.py`, `chk_canon.log` | separate Python normal form: 50,483 distinct classes; all second rows of `r2_all.rows` are in the list (109 classes hit). Needs `rows1_n20_all.txt` and `r2_all.rows`. |
| `pg_ctrl.py` | controls: arrays of PG(2, 8) (h = 2, U = Z₂) and PG(2, 16) (h = 2, two choices of U ≅ Z₂²) with the check of (E) and of one changed entry; writes `ctrl_<name>_s<seed>.rows` (first t rows), `.full`, `.row1norm` |
| `ctrl_ext.py`, `ctrl_ext.log` | runs `std1 ext` on the real first t rows; the real row t + 1 is found 18/18. Outputs `ctrl_*_out.log/.sol[.gz]/.fcount` |
| `rows1_n8.txt`, `n8_r2.*`, `n8_r3.*`, `n8_r4.*` | the whole pipeline for n = 8 (h = 2, λ = 2): 7 → 1,270 → 1,216 → 768 complete arrays |
| `t4*.txt.orb` | orbit sizes of the h = 4 test runs (2,138 classes) |

Reproduction (n = 20): `std1 rows1 5 5 rows1_n20.txt`; then `std1 ext2 5 4 5 rows1_n20.txt 0 50483 e2_all` (or in parts with `run_ext2.sh`); collect the arrays of the `.sol` files into `r2_all.rows`; `std1 ext2 5 4 5 r2_all.rows 0 4315 e3_all`. In the original run the four files v2, v4, v5, rest (union = all 50,483 classes) were used instead of `rows1_n20.txt`; about 30 CPU minutes in all.

## independent/ (Program 2, Rust and Python)

Written from the mathematical description in `summary.md` and `log.md` only, without reading the programs or outputs above.

`r25/` builds with `cargo build --release` (Rust 2024 edition, dependency `rustc-hash`). The block length h is set by the environment variable `R25_H` (default 5). `idle.ps1 out args…` and `idle2.ps1 exe out args…` start the program at Idle priority with stdout to `out` and stderr to `out.err`. The logs were produced by successive builds of this source (v2 to v5; the source is that of v5); the counts did not change between builds.

| file | content |
|---|---|
| `r25/src/main.rs`, `common.rs` | modes `stats`, `rows1 threads out`, `ext rowsfile prefix threads [allv]`, `dump rowsfile`, `canon rowsfile` |
| `r25/src/rows1.rs` | row 1: key orbits under G₉₆, first block fixed to an orbit representative, table of key pairs bounded by 5J − k₁ and a loop over the second block; normal form by the smallest image; total N counted separately |
| `r25/src/ext.rs` | later rows: for each v = 0..3 the compatible functions with f(0, 0) = v by meet in the middle (left = k ∈ {0, 1} and (0, 2), (1, 2)), self-condition, 4-sets; (E) checked from the definition on input and output. `allv` searches all four v even if one of them has no candidate. `dump` prints all compatible functions. |
| `stats.out` | 331,776 states, 65,254 keys, 66,356 shift classes |
| `rows1_h2.*` … `rows1_h5.*` | `R25_H=h r25 rows1 threads rows1_hh.txt`: h = 2, 3, 4, 5 give N = 2,112; 4,243,584; 457,756,416; 68,329,620,000 and 7, 78, 2,138, 50,483 classes, orbit sum MATCH. `rows1_h5.txt.gz` is the list of 50,483 classes. |
| `h5/e2.log.gz`, `h5/e2.sol`, `h5/e2.out.err` | row 2: `r25 ext r1.txt e2 14` in `h5/` (r1.txt = `rows1_h5.txt`). Each log line: `item compat c0 c1 c2 c3 auto a0 a1 a2 a3 rows r` (compatible and self-compatible functions for v = 0..3, rows 2). 109 classes with a row 2, 4,315 arrays |
| `h5/r2.txt` | the 4,315 arrays of `e2.sol` without the item number (input of row 3) |
| `h5/e3.log`, `h5/e3.out.err` | row 3: `r25 ext r2.txt e3 14 allv`: 4,235 arrays with no candidate, 80 with one per v, no self-compatible candidate, rows 0 (empty `.sol`, not included) |
| `h5/sample40.txt`, `h5/s40.*`, `h5/t40.*` | 40 sampled rows 1 run with two builds (same results) |
| `chk_ext_np.py`, `h5/chk_s40.out`, `h5/chk_full16.out` | numpy re-check with left = blocks 0, 1, right = blocks 2, 3: `python chk_ext_np.py h5/sample40.txt h5/t40.log 6 1`, `python chk_ext_np.py h5/r1.txt h5/e2.log 16 7`; 22 items, 0 differences |
| `h5/r1_109.txt`, `h5/r1_109.ids` | the 109 rows 1 with a row 2 and their item numbers |
| `chk_r3_filter.py`, `h5/chk_r3_filter.out` | row 3 by a different route: 520,878 functions compatible with row 1 (re-checked, 0 violations), filtered by row 2 of each of the 4,315 arrays; agrees with `e3.log` for all 4,315. Needs `h5/r1.txt` and `h5/dump109.txt` (see below) |
| `pgctrl.py` | controls from the real planes: `python pgctrl.py q seed out` for q = 8 (h = 2) and q = 16 (h = 4, g of order 8 with the Frobenius x ↦ x⁴); writes the first t rows; `ctrl/pg*_s*.txt` |
| `ctrl/pre_*.txt`, `ctrl/x_*`, `ctrl/y_*`, `ctrl_find.py` | `r25 ext pre_q_s.txt x_q_s 2` (and `y_*` with a later build); `python ctrl_find.py ctrl/pgq_ss.txt ctrl/x_q_s.sol h`: the real row t + 1 is found for t = 1, 2, 3 (12/12) |
| `ctrl/r1_*.txt`, `ctrl/c_*.txt` | the real rows 1 and their normal forms by `r25 canon` (all in the lists of `rows1_h2.txt`, `rows1_h4.txt`) |
| `n8/`, `n8v4/` | the whole pipeline for h = 2 (n = 8) with two builds: 7 → 1,270 → 1,216 → 768 |
| `n12/` | the whole pipeline for h = 3 (not used for the theorem): 78 → 2,490 → 6,984 → 21,384 complete arrays |

Reproduction (n = 20): in `independent/`, `cargo build --release --manifest-path r25/Cargo.toml`; `r25 rows1 14 rows1_h5.txt`; copy `rows1_h5.txt` to `h5/r1.txt`; in `h5/`, `r25 ext r1.txt e2 14`, strip the first column of `e2.sol` into `r2.txt`, `r25 ext r2.txt e3 14 allv`.

## Not included

- Executables (`.exe`), build directories (`target/`), `__pycache__/`, process-id lists, empty files.
- `independent/h5/r1.txt`: identical to `independent/rows1_h5.txt` (gunzip and copy it there before running `chk_ext_np.py` or `chk_r3_filter.py`).
- `independent/h5/dump109.txt` (12.5 MB): regenerate in `independent/h5/` by `r25 dump r1_109.txt > dump109.txt` (all functions compatible with row 1 for the 109 rows 1, one line `index digits`), then run `python chk_r3_filter.py` in `independent/`.
