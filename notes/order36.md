# No collineation group of order 36

**Theorem 36.** A projective plane of order 20 has no collineation group of order 36.

**Corollary.** A {2, 3}-subgroup of Aut Π has order ≤ 27. (By Theorem 48 of [`order48.md`](order48.md) the order is ≤ 36. A {2, 3}-group of order 28 to 35 would have order 32, and a Sylow 2-subgroup has order ≤ 16 by Theorem C of [`order4.md`](order4.md). So after Theorem 36 the next possible order is 27.)

The overall bound |Aut Π| ≤ 50 is not changed: it comes from the {2, 5}-groups.

| part | method | confidence |
|---|---|---|
| the five groups and the orbits (§1) | by hand, derived twice independently; the model checked on PG(2, 8) | 93% |
| the equations (§2) | by hand, derived twice independently, in two different normalisations; every equation checked on PG(2, 8) | 93% |
| no array (§3) | computer, two independent programs (C++ and Rust, different normal forms and search orders); controls on PG(2, 8) | 96% |
| Theorem 36 | | 90% |

## 1. The groups and the orbits

By Corollary 11.3 of [`charparity.md`](charparity.md) and §4 of [`parity.md`](parity.md), a subgroup H of order 36 is H = M ⋊ ⟨u⟩, where:

- M = O₃(H) has order 9 and fixes a Fano subplane F pointwise (M is Z₉, or Z₃² of type α);
- u has order 4.

There are five groups:

| H | K = H/⟨t⟩ | K̄ = K/Z (see §2) |
|---|---|---|
| Z₃₆ | Z₁₈ | Z₆ |
| Z₉ ⋊ Z₄ | D₁₈ | S₃ |
| Z₃² × Z₄ | Z₃ × Z₆ | Z₆ |
| Z₃² ⋊ Z₄ (u ↦ −I) | Dih(Z₃²) | S₃ |
| Z₃ × Dic₃ | Z₃ × S₃ | Z₆ or S₃ (two choices of Z) |

The involution t = u² is central. It is an elation (Baer), with centre C and axis ℓ.

- F ∩ ℓ = {C, R₁, R₂}, and the lines of F through C are ℓ, m₁, m₂.
- u acts on F with order 4: it swaps R₁ ↔ R₂ and m₁ ↔ m₂.
- An element of order 4 fixes exactly one point (Theorem C1 of [`order4.md`](order4.md)). M is semiregular off F. Hence K = H/⟨t⟩, of order 18, is regular on the 18 points of ℓ ∖ F, and dually on the 18 lines through C not in F.

**The quotient by t.**
- *Point classes:* the t-orbits of the points off ℓ. Each is 2 points on one line through C, and there are 200 of them.
- *Line classes:* the t-orbits of the lines not through C. Each is 2 lines through one point of ℓ, and there are 200 of them.
- Two point classes on different lines through C share exactly 2 line classes; two on the same line share none. Dually for line classes.
- So the classes form a symmetric transversal design STD₂[20; 10], on which K acts.

**K-orbits.**
- *Point classes:*
  - 10 regular orbits X₀, …, X₉, each meeting a fixed line m₀ (through C, not in F) in one class;
  - one regular orbit X₁₁ on m₁ ∪ m₂;
  - one orbit of length 2, the classes of F on m₁ and m₂ (stabiliser M).
- *Line classes:* the same pattern. There are 10 regular orbits Y₀, …, Y₉ through a fixed point R₀ ∈ ℓ ∖ F, one regular orbit Y_* through R₁ and R₂, and the two classes of F through R₁ and R₂.
- In all there are 15 point orbits on the 421 points of Π, and as many line orbits.

## 2. The array and the three stages

For levels i, j put D_ij = {g ∈ K : X_i I gY_j} ⊂ K.

- Each row and each column of (D_ij) is a partition of K.
- The column * and the row 11 have 1 or 2 elements in each cell, with fixed parts in M and in ūM.
- The condition that two point classes on different lines through C share exactly 2 line classes becomes, for levels i, i′ and u ∈ K,

  [Σ_j D_ij D_i′j⁻¹]_u + [D_{i,*} D_{i′,*}⁻¹]_u + φ(i, i′, u) = 2 (u ≠ 1), 0 (u = 1, i ≠ i′),

  with a correction term φ for the rows 0, 1 (the levels on m₀ that lie on the two lines of F through R₁ and R₂). The dual conditions hold for columns.

Writing these group-ring equations needs only K and the shape of the orbits, so they hold for all five groups. The array is projected to three successively finer quotients.

1. **Stage A (K → 1).** S = (|D_ij|) is a 10 × 10 matrix.
   - Row and column sums are 18, the norms are 50 (44 for the two special rows), and the inner products are 30, 32 or 24.
   - There are exactly two special rows and two special columns. The derivation also gives the linear equations S f = 4j − 2e and Sᵀe = 4j − 2f, where e and f mark the special rows and columns.
2. **Stage B (K → K/M̄ ≅ Z₂).** Here d_ij = |D_ij ∩ M̄| − |D_ij ∩ ūM̄|.
   - D Dᵀ = 20I − 2J − 10εεᵀ, where ε is +1 on one special row and −1 on the other, and the same holds for Dᵀ D.
   - The two special rows of d are equal, and so are the two special columns.
   - d ≡ |D_ij| (mod 2).
3. **Stage C (K → K̄ = K/Z, Z ≅ Z₃ normal in K).** Here E_ij(k) = |D_ij ∩ kZ| for k ∈ K̄.
   - The equations are the pushed-forward group-ring equations in ℕ[K̄].
   - K̄ is Z₆ or S₃ (table above). So two searches, K̄ = Z₆ and K̄ = S₃, cover all five groups.

## 3. Search

**Program 1** (C++; `orba.cpp`, `orbb.py`, `canonb.cpp`, `orbc2.cpp`). Rows 2 to 9 and columns 2 to 9 are put in lexicographic order.

| stage | result |
|---|---|
| A | 1,296 matrices S |
| B | 68 of them carry some d. There are 9,788 pairs (S, d), forming **320 classes** under the row and column permutations and the swaps (row 0 ↔ row 1, d → −d) and (column 0 ↔ column 1, d → −d). The 320 classes are closed under transposition (the dual plane). |
| C, K̄ = S₃ | all 320 classes: **0 arrays**. At most 3 of the 10 rows can be filled (up to 1,116 partial arrays of 3 rows); no 4-row array. 243 s CPU. |
| C, K̄ = Z₆ | first the 193 classes left after identifying each transposed pair; then the other 127 directly. **All 320 classes: 0 arrays.** At most 4 rows (up to 40 partial arrays); no 5-row array. 2,609 s CPU. |

A second search order for S₃ also gave 0 on the first 86 classes.

**Program 2** (Rust, `independent/`). It was written from the statement and a summary of the method, without reading Program 1. Its normal form is the lexicographically largest row-major string under the permutations within the blocks. It uses the extra linear equations of Stage A. It searches Stage C row by row, listing for each level every row that satisfies its own equations (1.9 × 10⁴ to 1.2 × 10⁵ rows), with forward checking.

| stage | result |
|---|---|
| A | 272 classes of S (157 if transposition is also used) |
| B | 18 classes of S carry some d; 2,672 pairs (representative S, d). Under row and column permutations: **320 classes, as in Program 1**. Under permutations, sign and transposition: 96 classes |
| C, K̄ = S₃ | the 96 classes and also all 320 classes: **0 arrays** |
| C, K̄ = Z₆ | the 96 classes: **0 arrays**. 22,524 s CPU |

The counts 1,296 and 9,788 use a normalisation different from Program 2 and were not matched one by one. The final count of 320 classes agrees.

## 4. Controls

The model has the same shape for n = 2 + 2|M|. PG(2, 8) with |M| = 3 is the control: there M is generated by the Frobenius map (which fixes PG(2, 2) pointwise), and u ∈ GL(3, 2) has order 4.

1. *Equations (both programs).* The arrays computed from the real plane satisfy every equation of §2, in Program 1 for H = Z₃ × Z₄ and in Program 2 for Z₁₂ with the quotients Q = K and Q = K/M̄. There are 0 violations.
2. *Search, Program 1.*
   - The general version `orbc2g`, run on the real (S, d), finds with K̄ = Z₆ exactly one array: the array of PG(2, 8). Without the normal form it finds 6, the order of the symmetry.
   - With K̄ = S₃ it finds 0.
3. *Search, Program 2.*
   - Planting the real (S, d), the search finds the real plane among its solutions.
   - The free search finds 108 solutions for Z₁₂, each a valid STD₂[8; 4].
   - The sign and transposition maps send all 108 solutions to solutions. This supports the reduction from 320 to 96 classes.
   - The search for Dic₃ finds 0, which agrees with Dic₃ not occurring in PG(2, 8). A CP-SAT model (n = 8 only) agrees.
4. *Independent counts, Program 1.* Numbers of candidates and compatible pairs counted from the definition in numpy: 878,688 (S₃) and 10,265,400 (Z₆), the same as the C++ code. Random relabellings of Stages A and B (51,840 and 10,000 trials) found nothing missing.
5. *Fast and direct checks, Program 2.* The fast test and a direct computation agree on 668,804 pairs.

## 5. What it uses

- Corollary 11.3 of [`charparity.md`](charparity.md) and §4 of [`parity.md`](parity.md): the list of groups of order 36.
- Theorem C1 of [`order4.md`](order4.md): an element of order 4 fixes one point.
- Baer: involutions are elations.
- Fixed structures of elements of order 3 (Fano type).

No CFSG.

Programs and logs: [`code/order36/`](../code/order36/).
