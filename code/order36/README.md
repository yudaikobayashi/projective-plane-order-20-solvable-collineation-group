# Theorem 36: programs

Programs for [`../../notes/order36.md`](../../notes/order36.md) (no collineation group of order 36). The independent re-computation is in [`independent/`](independent/).

C++: `g++ -O2 -std=c++17`. Python 3 with NumPy. Rust: `cargo build --release` in `independent/`. The numbers in the logs are those of the original runs. File names (and the names in the files) were lowercased for publication.

## Program 1 (C++ and Python)

| file | content |
|---|---|
| `orba.cpp`, `orba.txt` | Stage A: the 1,296 matrices S |
| `orbb.py`, `orbb.txt.gz` | Stage B: the 9,788 pairs (S, d) |
| `canonb.cpp`, `orbb_u.txt` | the 320 classes of (S, d) |
| `canont.cpp`, `canont.out`, `transpose_map.txt` | transposition (dual plane) on the 320 classes: closed, 62 self-dual |
| `orbc2.cpp` | Stage C over K̄ = Z₆ or S₃ |
| `orbc2_s3.log` | K̄ = S₃, 320 lines, every one `sols 0`; `orbc2_s3_old.log`: another search order, first 86 classes |
| `orbc2_z6.log`, `orbc2_z6_b.log` | K̄ = Z₆, the 193 classes left after identifying transposed pairs (`skip_z6.txt` lists the 127 skipped) |
| `orbc2_z6_dual.log`, `orbc2_z6_dual_b.log` | K̄ = Z₆, the 127 skipped classes, run directly (`skip_z6_dual.txt`) |
| `status_z6.py` | summary of the Z₆ logs (193 of 193, 127 of 127, 0 solutions) |
| `orbc2g.cpp`, `pg8_control.py`, `pg8_sd.txt`, `orbc2_*_pg8*.log`, `orbc2_z6_pg8.sol` | the PG(2, 8) control: the model checked on the real plane, and the general search finding its array |
| `orbc2d.cpp`, `check_pairs.py`, `orbc2_*_chk.log` | numbers of candidates and compatible pairs, C++ against NumPy |
| `check_model.py` | the equations of Stages A, B and C against the sums of the conditions over K, for the five groups |
| `check_orba.py`, `check_orbb.py` | random relabellings of Stages A and B: nothing missing |

## independent/ (Program 2, Rust)

Written from the statement and a summary of the method, without reading the files above.

| file | content |
|---|---|
| `src/*.rs`, `Cargo.toml`, `Cargo.lock` | `stagea m out`, `stageb m afile out`, `stagec m kname z bfile donefile lo hi` (resumable), `pg8` (control), `qinfo` (K̄ for each group and Z); `rows.rs` is the Stage C search used for n = 20 |
| `a_m9.txt` | Stage A (272 classes) |
| `b_m9.txt`, `b_m9.txt.log`, `stageb_m9.out` | Stage B: 96 classes under permutations, sign and transposition |
| `b_m9_v2.txt.perm`, `b_m9_v2.txt.log` | the 320 classes under permutations only |
| `c_done/z6_*.done` | K̄ = Z₆ on the 96 classes: `sols=0 complete=true` on every line |
| `c_done/s3_a.done`, `c_done/s3_b.done`, `c_done/s3_perm320*.done` | K̄ = S₃ on the 96 classes and on all 320 classes: 0 |
| `a_m3.txt`, `b_m3.txt` | the same stages for the PG(2, 8) control (|M| = 3) |
| `run_c2.sh` | the Z₆ run in four ranges |
| `stagec_cpsat.py` | a CP-SAT model of Stage C (agrees for n = 8; does not finish for n = 20) |
