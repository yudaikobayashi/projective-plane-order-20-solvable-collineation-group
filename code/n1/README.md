# Theorem N1: controls

Programs for [`../../notes/n1.md`](../../notes/n1.md) (an element of order 5 with a_τ = 3 commutes with no involution). Theorem N1 is proved by hand; these programs are controls only and are not used in the proof. The independent control is in [`independent/`](independent/).

Python 3 (numpy for `n1_check.py`). Each program runs in under a minute: `python file.py`.

| file | content |
|---|---|
| `ctrl_pg16.py`, `ctrl_pg16.log` | the counting of §2 of the note in PG(2, 16) with H = ⟨τ⟩ ≅ Z₄, τ(x, y) = (x⁴ + a, y⁴), a ∉ GF(4), t = τ² an elation: for all 48 point orbits X, statement (a) at the 4 fixed points of l other than c, Σ P = 2 per τ-orbit on l, Σ P² = 14, and P·P′ = 2 − s or 4 − s for every pair; `ALL OK` |
| `n1_check.py`, `n1_check.log` | the last steps (§3, §4.2): the partitions of 5 with square sum 13 (only 3 + 2) and 21 (none), the minimal eigenvalue of the Gram matrix 14I + J − 12(S + Sᵀ) for every cycle type of σ without fixed points and 2-cycles (all negative), and the bound ε₁ · ε₃ ≥ 7 |

## independent/

Written by the second author from the statement and a short summary only, without reading the files above. The comments are in Japanese.

| file | content |
|---|---|
| `control_pg16.py` | PG(2, 16) in homogeneous coordinates, τ(X : Y : Z) = (X⁴ + aZ⁴ : Y⁴ + bZ⁴ : Z⁴), a ∉ GF(4), b = 0 or b ∉ GF(4) (the centre of the elation τ² in different directions). It checks that H is semiregular off l and that τ² is a (c, l)-elation, then statement (a), the identities of (b) pointwise (for every point x of every orbit X and every orbit X′), and that x lies on exactly P lines of each line orbit |
| `control_out.txt` | the output: four choices of (a, b) (field elements as integers in GF(2)[w]/(w⁴ + w + 1)), 64 point orbits, 64 line orbits, 4 fixed points R, 12 non-fixed points of l, 16,384 checks each, all `OK` |
