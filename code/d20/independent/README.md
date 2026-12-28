# Theorem D20: independent re-computation (Program 2)

A second program for [`../../../notes/d20.md`](../../../notes/d20.md), in Rust, sharing no code with Program 1. D₂₀ is the dihedral group of order 20; here the element 2i + j is ρ^i s^j. The program makes its own group tables, automorphisms, normal forms and representatives.

Build: `RUSTFLAGS="-C target-cpu=native" cargo build --release` (needs a processor with AVX-512, including VPOPCNTDQ; no crates; the lock file uses a Windows call), and copy `target/release/recheck_d20.exe` to this folder.

| command | content |
|---|---|
| `recheck_d20 enum D20 out/d20 <part> <nparts>` | all normalised orthomorphisms, in 361 tasks (θ(1), θ(2)); the lexicographic minimum of every class |
| `recheck_d20 merge D20 out/d20` | collects the tasks, writes `out/d20.reps` (47 MB, not included; SHA-256 `2d1591c9652f8e4fe5b25f9c780f62323cec669a2364857941a794c8b118675c`), checks the sum of the class sizes |
| `recheck_d20 run <group> <reps> <cell mode> <part> <nparts> <log>` | the search for all classes. Cell mode 0: last column, largest missing value; 1: first column, smallest missing value. The group is a name or a table file |
| `recheck_d20 foreign ../groups/d20.txt ../d20.reps out/d20.reps` | the representatives of Program 1 in the numbering and normal form of Program 2, compared with its own list (writes `out/map_mine_to_theirs.txt`, not included) |
| `recheck_d20 col <group> <reps> <classes>` | the number of neighbours of θ, summed over the free cells of a column, for four columns (order 20) |
| `recheck_d20 orbit <group> <reps> <step>` | the size of the class by listing all images, for a sample |
| `launch.ps1 enum`, `runa`, `runb` | starts (or resumes) the four parts of the enumeration, of run A and of run B |

| file | content |
|---|---|
| `Cargo.toml`, `Cargo.lock`, `src/main.rs` | the program |
| `logs/d20.enum0.log` … `d20.enum3.log` | the enumeration, one line per task: 7,043,328,000 orthomorphisms, 1,471,625 representatives |
| `logs/a0.log.gz` … `a3.log.gz` | **run A** (own representatives, cell mode 0), one line per class: `C class 4th-rows 5th-rows 6th-rows 7th-rows largest-number-of-rows nodes complete(0/1) ok` |
| `logs/b0.log.gz` … `b3.log.gz` | **run B** (representatives and group table of Program 1, cell mode 1), the same format |
| `logs/runa*.txt`, `runb*.txt` | the last line of output of each process (about 4.3 and 5.2 hours on 4 threads) |
| `logs/foreign.log`, `logs/orbit.log` | output of `foreign` (same set of classes) and `orbit` (691 classes); repeat runs made for this repository |
| `summary.awk` | totals of a log: `zcat logs/a?.log.gz \| awk -f summary.awk`. The comparison with Program 1 is in `../account.py` |
| `ctl/` | controls. `<group>.enum0.log`, `<group>.reps`: classes of the small groups; `<group>.run0.log`, `.run1.log`: the search for all classes in both cell modes (the number before `ok` is 1 for a class contained in a complete matrix; for order 5 there are fewer columns). `z2p3`, `z2p4`, `z3p2` are Z₂³, Z₂⁴, Z₃² (`Z2^3`, `Z2^4`, `Z3^2` on the command line). `d20.col.log`: `col` for the classes 0, 1, 2, 1471624 of Program 1 (a repeat run made for this repository) |

For the numbers 452, 266, 272, 4480 in `ctl/d20.col.log` see §6 of the note.
