# Code for Theorem 40 (no subgroup of order 40)

See [`../../notes/order40.md`](../../notes/order40.md).

Program 1 (C++ + Python):
- `kstd.cpp`: rows of the quotient array (one orbit, 5 levels); `kstd d10a0`, `kstd z10a0`. `kstd10.cpp`: extension to 10 levels with the dual condition (`kstd10 d10a0 real10 a b`, `kstd10 z10a0 real10 a b`; resumable from `kstd10_<case>_<a>_<b>.ck`). `dualcheck.py`: dual condition on the 5-level arrays.
- `s8.cpp`: a_tau = 4, the 10 x 10 array over Z4 x Z2; `s8.log` (FINAL line), `s8_classes.log`. `check_s8.py`: the number of rows compatible with row 1 by characters.
- Logs: `kstd_d10a0.log`, `kstd10_d10a0.log`, `kstd10_d10a0_195_198.log`; the z10a0 logs are added when the run is complete.

Program 2 (`independent/`, Rust, written without reading program 1): `src/bin/kclq.rs` (a_tau = 0, D10 and Z10, clique search over 10 levels), `src/bin/s8i.rs` (a_tau = 4, f-layer then e-layer), `src/bin/pg16.rs` (PG(2, 16) controls), `src/lib.rs`; `runs/` has the logs (`b1_d10.*`, `b2a_z10.*`, `b2b_z10.*`, `b2c_z10.*`, `b3_m10.*`); `LOG.md` (Japanese) has the commands and details.
