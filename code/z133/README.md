# Z₁₉ × Z₇: a homology of order 19 commuting with an element of order 7

Programs for Proposition H7 in [`../../notes/homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md): a plane of order 20 has no homology of order 19 commuting with a collineation of order 7. The reduction (§1 of that note) gives an array φ[i][j][d] ∈ Z_N (i, j < B, d < T, hole at φ[i][i][0]), with N = n − 1 and B·T = n + 1. For n = 20: N = 19, B = 3, T = 7.

- `zsearch.c`: depth-first search over the cells in a fixed order, pruning by the sets of differences. Optional resume file.
- `zcheck.c`: written separately, without looking at `zsearch.c`. Depth-first search with dynamic cell choice (fewest remaining values) and forward checking on difference bitmasks.
- `verify.py`: builds the plane from each solution line (`SOL ...`) written by `zcheck` and checks that any two lines meet in exactly one point.

The two programs normalise slightly differently when T = 1, so their solution counts differ there (see below).

## Build

```
gcc -O2 -o zsearch zsearch.c
gcc -O2 -o zcheck zcheck.c
```

On Windows, `zsearch` lowers its own priority (`#ifdef _WIN32`). Nothing else is platform dependent.

## The result for n = 20

```
zcheck 19 3 7
```
Expected last line (progress lines go to stderr):
```
RESULT N=19 B=3 T=7 pairs=60 sol=0 nodes=540900473 time=...s (complete)
```
About 8 minutes on one core of the author's PC.

```
zsearch 19 3 7 1000000 done19.txt
```
Expected last line:
```
zsearch N=19 B=3 T=7: nodes=924758021 sols=0 blocks: 0 0 0
```
About 8 minutes. The file `done19.txt` records the 684 subtasks (values of the first three free cells); rerunning with the same file resumes and adds up the counts.

Also `zcheck 19 1 21` gives `sol=0 nodes=1810752769` (about 14 minutes). This case (a Z₂₁ semiregular on L) is implied by T = 7.

## Controls

Usage: `zcheck N B T [maxsol] [solfile] [normlev]` (maxsol 0 = count all; normlev 0 = full normalisation, 1 = without the unit-multiple restriction, 2 = none). Solutions can be checked with `python verify.py N B T solfile`.

| n | N | B, T | `zcheck` solutions | `zsearch` solutions | `verify.py` |
|---|---|---|---|---|---|
| 4 | 3 | 1, 5 | 1 | 1 | all planes |
| 4 | 3 | 5, 1 | 1 | 4 | all planes |
| 6 | 5 | 1, 7 | 0 | 0 | — |
| 6 | 5 | 7, 1 | 0 | 0 | — |
| 8 | 7 | 1, 9 | 1 | 1 | all planes |
| 8 | 7 | 3, 3 | 36 | 36 | all planes |
| 8 | 7 | 9, 1 | 240 | 2880 | all planes |
| 10 | 9 | 1, 11 | 0 | 0 | — |
| 10 | 9 | 11, 1 | 0 (478,828,342 nodes, about 8 minutes) | — | — |
| 16 | 15 | 1, 17 | 3 | — | all planes |
| **20** | **19** | **3, 7** | **0** | **0** | — |
| **20** | **19** | **1, 21** | **0** | — | — |

- n = 4, 8, 16: the planes PG(2, q) occur, as they should. n = 6, 10: there is no plane, and no solution is found.
- **T = 1 counts.** `zsearch` fixes one cell fewer when T = 1, so its count is larger: for (7, 9, 1), `zcheck` with normlev 1 gives 1440, and 2 × 1440 = 2880 is the `zsearch` count.
- **The normalisation loses nothing.** The count with normlev 2 (no normalisation) equals the count with normlev 1 (shifts fixed) × N^{2B−1}: PG(2, 4), B = 5: 2 → 39,366 = 2 · 3⁹; PG(2, 8), B = T = 3: 36 → 605,052 = 36 · 7⁵; PG(2, 8), B = 1, T = 9: 6 → 42.

Node counts of the two programs differ for the same input; they search differently.
