# Theorem Z2Z10: programs

Programs and logs for [`../../notes/z2xz10.md`](../../notes/z2xz10.md): there is no (G, 20, 1)-difference matrix with 20 rows over G = Z₂ × Z₁₀ = Z₂² × Z₅.

The logs are those of the original run; only file names were changed (all lower case here).

| file | content |
|---|---|
| `src/main.rs`, `Cargo.toml` | the program (Rust, no packages). Build: `RUSTFLAGS="-C target-cpu=native" cargo build --release` |
| `z2x2x5.txt` | the group: the order, the multiplication table (element 0 is the identity), the number of automorphisms, the automorphisms |
| `repcheck.cpp` | check of the list of representatives that does not use the Rust program |
| `verify_complete.py` | checks a matrix written by the program from the definition (used in the controls; the run on Z₂² × Z₅ wrote none) |
| `resplit.py` | distributes the finished lines of a run with 4 parts over 12 parts (used once, at 73.5%) |
| `logs/stage1_merge.txt` | stage 1: number of orthomorphisms, classes, stabilisers |
| `logs/stage1_repcheck.txt` | the output of `repcheck` |
| `logs/stage2_status.txt` | stage 2: the totals over all 12,119,401 classes |
| `logs/five_rows.txt.gz` | the 180,145 classes with five rows: number of 4th rows, of pairs, of 6th rows |
| `logs/controls.txt`, `logs/controls_samples.txt` | the controls of §3 of the note |
| `logs/sha256.txt` | SHA-256 of the files that are not included |

**Not included** (too large): the list of representatives `Z.reps` (12,119,401 records of 32 bytes: θ(0), …, θ(19), zeros, and stab(θ) at offset 28; 388 MB) and the logs `part0.log`, …, `part11.log` with one line per class (`C class 4th-rows pairs max-rows nodes complete ok`; 275 MB). Both are reproduced by the commands below; `Z.reps` is determined by the group table, and the lines of the logs are determined by `Z.reps`.

## Commands

```
prod_z2x2x5 enum z2x2x5.txt reps/Z <part> 4        (part = 0..3; stage 1)
prod_z2x2x5 merge z2x2x5.txt reps/Z                (writes reps/Z.reps)
prod_z2x2x5 run z2x2x5.txt reps/Z.reps 2 1 <part> 12 out   (part = 0..11; stage 2: two cells, first column and smallest values)
prod_z2x2x5 status z2x2x5.txt out                  (one line of totals)
```

A run can be stopped (a file `out/STOP`, or killing the process) and started again with the same command; finished classes are skipped. A class that reached 20 rows would be written to `out/COMPLETE<part>.txt` after a check of all pairs of rows.
