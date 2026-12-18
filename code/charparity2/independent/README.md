# Independent re-checks for charparity2

Programs written for the independent re-checks of [`../../../notes/charparity2.md`](../../../notes/charparity2.md), without using the author's programs in [`../`](../). Python 3, standard library only; run from this folder. On Windows set `PYTHONIOENCODING=utf-8`; `grp16.py` and `ctl_q3f.py` lower their own priority to Idle.

The comments and labels were translated from Japanese for this repository; all scripts were re-run after the translation, with the same numbers.

Most of these programs are **controls** (the results of the note are by hand). Two of them also re-check a result directly: `grp16.py` re-checks the group list of Proposition 14.1, and `review_h_2o.py` re-checks Theorem 16.2 by enumerating all possible shapes.

| script | checks | command | output | time |
|---|---|---|---|---|
| `grp16.py` | Proposition 14.1 (§2) | `python grp16.py` | `grp16.log` | about 1 s |
| `ctl_q3f.py` | Lemma Q3 (§3), the isometry over Q (§5), the candidates of §4 | `python ctl_q3f.py` | `ctl_q3f.log` | about 10 s |
| `review_h_2o.py` | Theorem 16.2 (§7), Lemma 16.1 (§6); controls | `python review_h_2o.py` | `review_h_2o.log` | about 2 s |
| `review_h_sens.py` | sensitivity of the controls of `review_h_2o.py` | `python review_h_sens.py` | `review_h_sens.log` | under 1 s |
| `review_h_sl23.py` | the shape of SL(2, 3) (§6) | `python review_h_sl23.py` | `review_h_sl23.log` | under 1 s |

`review_h_sens.py` and `review_h_sl23.py` import `review_h_2o.py`.

## `grp16.py`: the groups of order 16 (Proposition 14.1)

Builds the **14 groups of order 16** from its own multiplication tables (cyclic groups, direct products, semidirect products Z_m ⋊ Z_k, dicyclic groups, and the Pauli group over F₅), checks associativity on all triples, and checks that the 14 are pairwise non-isomorphic by invariants (abelian or not, distribution of element orders, |Z|, exponent of Z, |Φ|, |G′|).

- At most 3 involutions: **Z₁₆, Z₈ × Z₂, Z₄ × Z₄, Z₂ × Q₈, Q₁₆, M₁₆, Z₄ ⋊ Z₄** (7 groups); the other 7 have 5 to 15 involutions.
- For these 7 it builds every possible action on the points: 25 regular orbits off ℓ, the point C, and every multiset of orbits on ℓ ∖ {C} with stabilisers containing Ω(S) and total length 20; for each it computes r_χ = (1/16) Σ_g χ(g) fix(g) for all characters χ of order 2 directly from the character sums, and keeps the shapes for which every r_χ is even (Lemma Q\*(a)).

| group | Ω ≤ Φ | shapes | shapes with all r_χ even |
|---|---|---|---|
| Z₈ × Z₂ | no | 36 | **0** |
| M₁₆ | no | 36 | **0** |
| Z₂ × Q₈ | no | 161 | **0** |
| Z₁₆ | yes | 56 | 28 |
| Q₁₆ | yes | 2078 | 255 |
| Z₄ × Z₄ | yes | 581 | 70 |
| Z₄ ⋊ Z₄ | yes | 581 | 70 |

So exactly Z₁₆, Q₁₆, Z₄ × Z₄ and Z₄ ⋊ Z₄ remain, as in Proposition 14.1. (Lemma 16.1 is not imposed here; it restricts the shapes of the four further, §6.)

## `ctl_q3f.py`: Lemma Q3 on a different sample, and the isometry over Q

**Sample.** Subgroups G of the monomial group of PG(2, p), p = 5, 7, 11, 13, 17, with p ∤ |G|. A homomorphism ρ to the rotation group of the cube (≅ S₄): a monomial matrix with entries d_i goes to the signed permutation matrix with entries (d_i/p), multiplied by −1 if its determinant is −1 (scalars go to the identity, so ρ is defined on PGL; the program checks this). Two kinds of characters: the 3-dimensional character when the image is A₄ or S₄ (lattice Z³, β = identity; example 2 type), and a 2-dimensional character when the image preserves a coordinate axis and is absolutely irreducible on the other two coordinates (e.g. D₈; δ ∈ {1, 2}, different from the S₃ example of the author's control).

**Lemma Q3.** Points and lines: **616 checks of 3-dimensional and 102 of 2-dimensional characters, no exception.** Sensitivity: without the sign (−1)^{r/2} the condition fails 112 times, without the discriminants δ_O 160 times (for p = 5 and the 2-dimensional character, 28 of 28).

**Isometry over Q.** For the real linear characters (trivial, with the correction for J; and the sign of the permutation of the three coordinate points), the isometry h_L ≅ p h_P is checked at every place (dimension, discriminant, Hasse invariants; the Hilbert symbols are self-tested by the product formula): **870 cases, no exception.**

**The candidate shapes for n = 20** (isometry over Q, all places): the shapes of 2O, (Z₄ × Z₄) ⋊ Z₃ (shapes A–D, and A/C swapped between points and lines) and Z₃ ⋊ Z₄ (two shapes) give **no contradiction**. The 2O shape tested here is the one found before Lemma 16.1 was used; 2O is excluded by Theorem 16.2, and of the shapes A–D of (Z₄ × Z₄) ⋊ Z₃ only D survives Lemma 16.1 (§6). These lines are kept as a record that the other primes (2, 3, 7) do not remove them either.

**Sensitivity.** A fictitious shape [1, 24, 4, 4, 4] + 48 × 8 passes Lemma P and the trivial-character condition of Lemma Q2 (odd number of orbits, v₂ + v₃ even), but v₂ is odd; the isometry over Q gives a **contradiction at the prime 2**, as §5 predicts.

## `review_h_2o.py`: 2O (Theorem 16.2)

Builds 2O as the 48 unit quaternions, its 8 irreducible characters (from the symmetric powers of SU(2), the rotation representation of S₄ and the sign; Σ d² = 48) and their Frobenius–Schur indicators (+1 for 1, sgn, the two 3-dimensional ones and the 2-dimensional one through S₃; −1 for the 2- and 4-dimensional faithful ones).

It lists the 11 classes of subgroups containing the central involution z, and all **475 G-sets of size 20** on ℓ ∖ {C}; to each it adds the points off ℓ (one orbit of length 16 with stabiliser Z₃, and 8 regular orbits) and C, and applies Lemma Q\* (all characters of orthogonal type and 5-adically self-conjugate) and Lemma Q2 (trivial and sign characters).

- With Lemma 16.1 and fix(ρ) = 2 on ℓ ∖ {C} imposed: 4 shapes, **all with a contradiction** (one by Q2 only, one by Q\* only, two by both). **No shape survives: 2O does not occur.**
- Without Lemma 16.1 (only fix(ρ) = 2): **2 shapes survive** Q\* and Q2. One has orbits of lengths 12, 6, 2 on ℓ ∖ {C}; the other has 2 fixed points of G and three orbits of length 6 (stabilisers Z₈, Q₈, Q₈). Both contradict Lemma 16.1. (Without the condition on ρ, 4 survive.)

**Controls.** 2O ≤ SL(2, p) (p ≡ ±1 mod 8) embedded as diag(A, 1) in PG(2, p), p = 7, 17, 23, and SL(2, 3) in PG(2, p), p = 5, 7, 11, 13: the same Q\* and Q2 tests on the actual point and line orbits give **no contradiction** in every case.

## `review_h_sens.py`: sensitivity

On the controls of `review_h_2o.py`: adding one regular orbit makes Q\* or Q2 fail in every case; dropping the sign (−1)^{r/2} from Q2 makes it fail for 2O in PG(2, 7) and for SL(2, 3) in PG(2, 11). So the implementation does not pass trivially.

## `review_h_sl23.py`: SL(2, 3)

All G-sets of size 20 on ℓ ∖ {C} with stabilisers containing z, with Lemmas Q\* and Q2: 5 shapes survive; with Lemma 16.1 **only one**, orbits of lengths (4, 4, 6, 6) on ℓ ∖ {C}, f₄ = 5, as in §6.

## What the controls show

In the controls (PG(2, p), p odd) the central involution is a homology, not an elation; a plane in which all hypotheses of Lemma 16.1 and Theorem 16.2 hold at once (involutions are elations, v_p(n) odd, p ∤ |G|) is not known (an elation in PG(2, q) needs q even, and then p = 2 divides |G|). So the controls check the implementation of Lemmas Q\*, Q2 and Q3 and the way they are applied; the application to n = 20 is the hand argument of the note, which `grp16.py` and `review_h_2o.py` re-check by enumeration.
