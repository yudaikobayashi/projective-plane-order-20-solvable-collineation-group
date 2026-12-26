# No collineation group of order 36

**Theorem 36.** A projective plane of order 20 has no collineation group of order 36.

**Corollary.** A {2, 3}-subgroup of Aut Π has order ≤ 27. (By Theorem 48 of [`order48.md`](order48.md) the order is ≤ 36. A {2, 3}-group of order 28 to 35 would have order 32, and a Sylow 2-subgroup has order ≤ 16 by Theorem C of [`order4.md`](order4.md). So after Theorem 36 the next possible order is 27.)

The overall bound |Aut Π| ≤ 50 is not changed: it comes from the {2, 5}-groups.

| part | method |
|---|---|
| the five groups and the orbits (§1) | by hand; derived three times independently; the model checked on PG(2, 8) |
| the equations (§2) | by hand; derived three times independently, in two different normalisations; every equation checked on PG(2, 8) |
| no array (§3) | computer; two independent programs (C++ and Rust, different normal forms and search orders), both over all classes and both quotients; controls on PG(2, 8) |

## 1. The groups and the orbits

Π is a projective plane of order 20 and H ≤ Aut Π has order 36. Put M = O₃(H).

**The five groups.** By Corollary 11.3 of [`charparity.md`](charparity.md) and §4 of [`parity.md`](parity.md), |M| = 9, and

- M = Z₉ and H is Z₃₆ or Z₉ ⋊ Z₄, or
- M = Z₃² of type α (all eight non-identity elements fix the same Fano subplane F pointwise) and H = M ⋊ ⟨u⟩ with u of order 4 and u² centralising M; u acts on M as 1, as −1, or as diag(1, −1).

(Count: there are 14 groups of order 36. Six have a cyclic Sylow 2-subgroup; these have a normal Sylow 3-subgroup, and they are the five below and Z₃² ⋊ Z₄ with u acting faithfully. In the last one the involution u² inverts M, which is impossible for elements of Fano type (Lemma 18 of [`order7.md`](order7.md)). The eight groups with Sylow 2-subgroup Z₂² are excluded in 11.3.)

**M fixes a Fano subplane pointwise.** For type α this is the definition. Let M = ⟨g⟩ ≅ Z₉. Then σ = g³ is of Fano type (Lemma 7 of [`sylow.md`](sylow.md)); put F = Fix(σ). H normalises ⟨σ⟩ and acts on F. The kernel of this action is a 3-group (an involution fixes only collinear points), so it is ⟨σ⟩ or M. If it were ⟨σ⟩, then H/⟨σ⟩, of order 12, would embed in PGL(3, 2); it contains the image of ⟨u⟩, cyclic of order 4, and a normal subgroup of order 3. But the normaliser of a subgroup of order 3 in PGL(3, 2) is S₃. So the kernel is M.

In both cases every non-identity element of M has fixed point set exactly F (an element of order 3 fixes 1 or 7 points), and M is semiregular on the points off F and on the lines not in F.

| H | K = H/⟨t⟩ | K̄ = K/Z (see §2) |
|---|---|---|
| Z₃₆ | Z₁₈ | Z₆ |
| Z₉ ⋊ Z₄ | D₁₈ | S₃ |
| Z₃² × Z₄ | Z₃ × Z₆ | Z₆ |
| Z₃² ⋊ Z₄ (u ↦ −I) | Dih(Z₃²) | S₃ |
| Z₃ × Dic₃ | Z₃ × S₃ | Z₆ or S₃ (two choices of Z) |

In all five groups t = u² is central. It is an elation (Baer), with centre C and axis ℓ.

- t acts on F as an involution of PGL(3, 2), that is, as an elation of F. Its fixed points in F lie on ℓ and its fixed lines in F pass through C. So ℓ is a line of F and C ∈ F: F ∩ ℓ = {C, R₁, R₂}, and the lines of F through C are ℓ, m₁, m₂.
- u acts on F faithfully, with order 4, and fixes C and ℓ. An element of order 4 fixes exactly one point and one line (Theorem C1 of [`order4.md`](order4.md)). So u swaps R₁ ↔ R₂ and m₁ ↔ m₂.
- Let R ∈ ℓ ∖ F. Its stabiliser H_R contains t. It contains no element of order 3 (M is semiregular off F), so it is a 2-group, and it contains no element of order 4 (such an element fixes only C). So H_R = ⟨t⟩, and K = H/⟨t⟩, of order 18, is regular on the 18 points of ℓ ∖ F. Dually K is regular on the 18 lines through C not in F.

**The quotient by t.**
- *Point classes:* the t-orbits of the points off ℓ. Each is 2 points on one line through C, and there are 200 of them.
- *Line classes:* the t-orbits of the lines not through C. Each is 2 lines through one point of ℓ, and there are 200 of them.
- A point class X and a line class Y are *incident* if some point of X is on some line of Y. (Then each point of X is on exactly one line of Y: a point on both lines of Y is on ℓ.)
- For a point class X and a point R ∈ ℓ ∖ {C}, exactly one line class through R is incident with X. Dually for a line class and a line through C.
- Two point classes {P, tP}, {Q, tQ} on different lines through C share exactly 2 line classes, those of PQ and of P·tQ (these lines do not pass through C, and the two classes are different because P ∉ CQ). Two point classes on the same line through C share none. Dually for line classes.
- So the classes form a symmetric transversal design STD₂[20; 10], on which K acts.

**K-orbits.**
- *Point classes:*
  - 10 regular orbits, with representatives X₀, …, X₉ (the *levels*) on a fixed line m₀ through C, not in F (K is regular on the 18 such lines);
  - one regular orbit, with representative X₁₁ on m₁: the 18 classes on m₁ ∪ m₂ off F (M is regular on the 9 classes of m₁ off F: if g{x, tx} = {x, tx} with g ∈ M, then g²x = x, so g = 1);
  - one orbit of length 2: ψ₁ = F ∩ m₁ ∖ {C} and ψ₂ = ūψ₁ (stabiliser M).
- *Line classes:* the same pattern. There are 10 regular orbits with representatives Y₀, …, Y₉ through a fixed point R₀ ∈ ℓ ∖ F, one regular orbit with representative Y_* through R₁, and the two classes φ₁, φ₂ = ūφ₁ of the lines of F through R₁ and R₂ other than ℓ.
- In all H has 15 point orbits on the 421 points of Π, and as many line orbits.
- ψ₁ and ψ₂ are incident with φ₁ and φ₂ (all four pairs). For g ∈ K: gφ₁ = φ₁ if g ∈ M, and gφ₁ = φ₂ otherwise; likewise for ψ.
- Exactly one level is incident with φ₁ and exactly one with φ₂, and these are different levels (a line of φ₁ and a line of φ₂ meet in a point of F, which is not on m₀). Call them X₀ (on φ₁) and X₁ (on φ₂). Dually Y₀ is the class through R₀ incident with ψ₁ and Y₁ the one incident with ψ₂. X₁₁ is not incident with φ₁ or φ₂, and Y_* is not incident with ψ₁ or ψ₂.

## 2. The array and the three stages

For i ∈ {0, …, 9, 11} and j ∈ {0, …, 9, *} put D_ij = {g ∈ K : X_i is incident with gY_j} ⊂ K. Then gX_i is incident with hY_j exactly when g⁻¹h ∈ D_ij.

- **Rows and columns.** For i ≤ 9 the sets D_i0, …, D_i9 partition K, and for j ≤ 9 the sets D_0j, …, D_9j partition K.
- **Column \*.** D_{i,*} = {m_i, n_i} with m_i ∈ M and n_i ∈ ūM for 2 ≤ i ≤ 9; D_{0,*} = {n₀} and D_{1,*} = {m₁}. The m_i (i ≠ 0) are the nine elements of M, and the n_i (i ≠ 1) the nine elements of ūM.
- **The main condition.** Count the line classes common to gX_i and g′X_i′ and put u = g⁻¹g′. For levels i, i′ ≤ 9 and u ∈ K:

  [Σ_{j ≤ 9} D_ij D_i′j⁻¹]_u + [D_{i,*} D_{i′,*}⁻¹]_u + φ(i, i′, u) = 2 (u ≠ 1), and = 0 for u = 1, i ≠ i′.

  Here [·]_u is the coefficient of u in the group ring ℤ[K], and φ counts the common classes among φ₁, φ₂: φ(i, i′, u) = 1 if {i, i′} ⊂ {0, 1} and either (i = i′ and u ∈ M) or (i ≠ i′ and u ∉ M); φ = 0 otherwise.
- **The ψ condition.** Counting the classes common to ψ₁ and gX_i gives |D_i0 ∩ M| + |D_i1 ∩ ūM| = |D_i0 ∩ ūM| + |D_i1 ∩ M| = 2 − [i ≤ 1].
- **The dual conditions** hold for the columns, with the row 11 in the role of the column *, ψ in the role of φ, and the columns 0, 1 in the role of the rows 0, 1.

These conditions use only K, the subgroup M of index 2 and the shape of the orbits, so they hold for all five groups. All of them are necessary conditions; the search below uses a part of them. The array is projected to three successively finer quotients.

1. **Stage A (K → 1).** S = (|D_ij|) is a 10 × 10 matrix. Summing the conditions over u:
   - row sums and column sums are 18;
   - Σ_j S_ij² = 50, or 44 for the rows 0, 1; Σ_j S_ij S_i′j = 30, or 32 if one of i, i′ is 0 or 1, or 24 for {i, i′} = {0, 1}; the same for columns;
   - S_i0 + S_i1 = 4, or 2 for i ≤ 1, and S_0j + S_1j = 4, or 2 for j ≤ 1. (In matrix form S f = 4j − 2e and Sᵀe = 4j − 2f, where e and f mark the special rows and columns.)
2. **Stage B (K → K/M ≅ Z₂).** d_ij = |D_ij ∩ M| − |D_ij ∩ ūM|. Applying the character of K with kernel M:
   - D Dᵀ = 20I − 2J − 10εεᵀ, where ε is +1 on one special row and −1 on the other, and the same holds for Dᵀ D. (Norms 18, or 8 for the special rows; inner products −2, or +8 for the two special rows.)
   - So the two special rows of d are equal, and so are the two special columns. The ψ condition gives d_i0 = d_i1 again.
   - d ≡ S (mod 2), |d_ij| ≤ S_ij, and the row and column sums of d are 0.
3. **Stage C (K → K̄ = K/Z, Z ≅ Z₃ normal in K).** E_ij(k) = |D_ij ∩ kZ| for k ∈ K̄, with 0 ≤ E_ij(k) ≤ 3. M̄ = M/Z has order 3.
   - Rows and columns: Σ_j E_ij = 3K̄ = Σ_i E_ij; the sum of E_ij over M̄ is (S_ij + d_ij)/2.
   - The main condition pushed forward to ℕ[K̄]: for i ≠ i′,

     [Σ_j E_ij E_i′j⁻¹]_u = 6 − 2[u = 1] − #{(x, y) ∈ D̄_{i,*} × D̄_{i′,*} : xy⁻¹ = u} − 3 [{i, i′} = {0, 1}] [u ∉ M̄],

     and for i = i′ ≥ 2 the left side is 22 at u = 1 and 6 − [u = d̄] − [u = d̄⁻¹] at u ≠ 1, where d = m_i n_i⁻¹; for i = i′ ≤ 1 it is 20 at u = 1, 3 at u ∈ M̄ ∖ {1} and 6 at u ∉ M̄. (The values sum to 50 and to 44.)
   - The images m̄_i (i ≠ 0) take each value of M̄ three times, and so do the n̄_i (i ≠ 1) in K̄ ∖ M̄. Changing the base of Y_* by an element of M we may take m₁ = 1.
   - K̄ is Z₆ or S₃ (table in §1): ū centralises or inverts M/Z. For Z₃ × Dic₃ either can be chosen. So two searches, K̄ = Z₆ and K̄ = S₃, cover all five groups.

**Symmetries.** The following operations map arrays of planes to arrays of planes.
- Permuting the levels 2, …, 9 and the columns 2, …, 9.
- *Base change* m₀ → gm₀ with g ∉ M: the rows 0 and 1 are exchanged and d → −d. Likewise R₀ → gR₀ for the columns.
- *Renaming* R₁ ↔ R₂: the rows 0 and 1 are exchanged and d is unchanged (so the two special rows of S are exchanged and nothing else). Likewise m₁ ↔ m₂ for the columns.
- Hence also d → −d alone.
- Transposition (S, d) → (Sᵀ, dᵀ): the dual plane, with the same group.
- In Stage C, for a fixed (S, d): base changes by elements of M̄ on both sides, E_ij(k) → E_ij(g⁻¹kh), and the automorphism of K̄ that inverts M̄ and fixes one element outside M̄. (These preserve the Stage C equations; the pair (m̄_i, n̄_i) is transformed accordingly, and the normalisation m₁ = 1 is kept by a base change of Y_*.)

## 3. Search

**Program 1** (C++; `orba.cpp`, `orbb.py`, `canonb.cpp`, `orbc2.cpp`). Rows 2 to 9 and columns 2 to 9 are put in lexicographic order.

| stage | result |
|---|---|
| A | 1,296 matrices S |
| B | 68 of them carry some d. There are 9,788 pairs (S, d), forming **320 classes** under the row and column permutations and the two base changes (row 0 ↔ row 1, d → −d) and (column 0 ↔ column 1, d → −d). The 320 classes are closed under transposition (the dual plane). |
| C, K̄ = S₃ | all 320 classes: **0 arrays**. At most 3 of the 10 rows can be filled (up to 1,116 partial arrays of 3 rows); no 4-row array. 243 s CPU. |
| C, K̄ = Z₆ | all 320 classes: **0 arrays**. At most 4 rows (up to 40 partial arrays); no 5-row array. 2,609 s CPU. (Run in two parts: first 193 classes containing at least one class of each transposed pair, then the other 127.) |

A second search order for S₃ also gave 0 on the first 86 classes.

**Program 2** (Rust, `independent/`). It was written from the statement and a summary of the method, without reading Program 1, and with its own derivation of the equations. Its normal form is the lexicographically largest row-major string under the permutations within the blocks (here the two special rows form a block: the renaming symmetry). It uses the linear equations of Stage A. It searches Stage C row by row, listing for each level every row that satisfies its own equations (1.9 × 10⁴ to 1.2 × 10⁵ rows), with forward checking.

| stage | result |
|---|---|
| A | 272 classes of S (157 if transposition is also used) |
| B | 18 classes of S carry some d; 2,672 pairs (representative S, d). Under the permutations within the blocks: **320 classes**. Under permutations, sign and transposition: 96 classes |
| C, K̄ = S₃ | the 96 classes and also all 320 classes: **0 arrays** |
| C, K̄ = Z₆ | the 96 classes (22,524 s CPU) and also all 320 classes: **0 arrays** |

**Comparison of the two lists of classes.** The two programs divide by different subgroups of the symmetry group: Program 1 by the permutations and the base changes, Program 2 by the permutations and the renamings. Both give 320 classes, but these are different partitions (the 320 representatives of Program 1 fall into 290 classes of Program 2, and those of Program 2 into 294 classes of Program 1). Under the group generated by both (permutations, the exchanges of the special rows and of the special columns, and d → −d) each list has **161 classes, and the two sets of 161 canonical forms are equal** (`check_classes.cpp`). So the Stage A and B results of the two programs agree class by class. The counts 1,296 and 9,788 depend on the normalisation of Program 1 and have no counterpart in Program 2.

## 4. Controls

The model has the same shape for n = 2 + 2|M|. PG(2, 8) with |M| = 3 is the control: there M is generated by the Frobenius map (which fixes PG(2, 2) pointwise), and u ∈ GL(3, 2) has order 4.

1. *Equations (both programs).* The arrays computed from the real plane satisfy every statement of §1 and §2 (orbits, partitions, the column \* and the row 11, the main condition with the term φ, the ψ condition, the dual conditions), in Program 1 for H = Z₃ × Z₄ (`pg8_control.py`) and in Program 2 for Z₁₂ with the quotients Q = K and Q = K/M̄. There are 0 violations.
2. *Search, Program 1.*
   - The general version `orbc2g`, run on the real (S, d), finds with K̄ = Z₆ exactly one array: the array of PG(2, 8). Without the normal form it finds 6, the order of the symmetry.
   - With K̄ = S₃ it finds 0.
3. *Search, Program 2.*
   - Planting the real (S, d), the search finds the real plane among its solutions.
   - The free search finds 108 solutions for Z₁₂, each a valid STD₂[8; 4].
   - The sign and transposition maps send all 108 solutions to solutions.
   - The search for Dic₃ finds 0, which agrees with Dic₃ not occurring in PG(2, 8). A CP-SAT model (n = 8 only) agrees.
4. *Independent counts, Program 1.* Numbers of candidates and compatible pairs counted from the definition in numpy: 878,688 (S₃) and 10,265,400 (Z₆), the same as the C++ code. Random relabellings of Stages A and B (51,840 and 10,000 trials) found nothing missing.
5. *Fast and direct checks, Program 2.* The fast test and a direct computation agree on 668,804 pairs.
6. *Reproduction.* `orbc2.cpp` was compiled afresh from the shipped source and rerun for K̄ = S₃ on all 320 classes: the numbers of candidates, the partial counts and the node counts are identical to `orbc2_s3.log` in every line.

## 5. What it uses

- Corollary 11.3 of [`charparity.md`](charparity.md) and §4 of [`parity.md`](parity.md): the list of groups of order 36.
- Lemma 7 of [`sylow.md`](sylow.md) and Lemma 18 of [`order7.md`](order7.md): the cube of an element of order 9 is of Fano type; no involution inverts an element of Fano type.
- Theorem C1 of [`order4.md`](order4.md): an element of order 4 fixes one point.
- Baer: involutions are elations.
- Fixed structures of elements of order 3 (Lemma 2 of [`sylow.md`](sylow.md)).

No CFSG.

Programs and logs: [`code/order36/`](../code/order36/).
