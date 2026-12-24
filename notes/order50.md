# No {2, 5}-subgroup of order 50

**Theorem 50.** Let Π be a projective plane of order 20. Then Aut Π has no subgroup of order 50.

With Theorem 40 of [`order40.md`](order40.md) (no subgroup of order 40), a {2, 5}-subgroup of Aut Π has order ≤ 25. **Hence either Aut Π ≅ Z₁₉, or |Aut Π| ≤ 27** (see the README for the other cases).

| part | method | confidence |
|---|---|---|
| the five groups and which hand result removes which (§1) | by hand | 96% |
| Theorem E: no subgroup of order 50 containing an elation subgroup of order 5 (§2) | by hand (model) + computer: three implementations (two written separately, one without look-ahead) with identical node counts at every depth; controls PG(2, 8), PG(2, 16) | 92% |
| Lemma 31: Z₅ × Z₁₀ is not of type (3, 1, 0, 0, 0, 0) (§3.2) | by hand; also by two computations | 95% |
| types (2, 2), (2, 1, 1), (1, 1, 1, 1) of Z₅ × Z₁₀ (§3) | by hand (model HQ) + computer, two independent programs (Python/C++ over H/U and lifted; Rust directly over H, different normal forms and splits); controls PG(2, 8) | 90% |
| Theorem 50 | | 88% |

## 1. The groups of order 50

Let H ≤ Aut Π have order 50. By Theorem 4 of [`solvable.md`](solvable.md) the Sylow 5-subgroup P (order 25) is normal and H fixes a flag (c, l); by Lemma 12.1 of [`order400.md`](order400.md) every involution of H is a (c, l)-elation and H is semiregular on the 400 points off l and on the 400 lines not through c. Up to isomorphism there are five groups of order 50:

| H | removed by |
|---|---|
| D₅₀ (an involution inverts an element of order 25) | Corollary A3 of [`order4.md`](order4.md) (by hand) |
| Z₅² ⋊ Z₂, the involution acting as −I | Lemma 4.1 of [`solvable.md`](solvable.md): the involution inverts every subgroup of order 5, so each consists of (c, l)-elations and Σ a_j = 24, against Proposition 2 (Σ a_j = 4) (by hand) |
| Z₅₀ | g⁵ (g of order 25) is a (c, l)-elation, so H has an elation subgroup U of order 5: Theorem E (§2) |
| Z₅ × D₁₀ | the Z₅ inverted by the involution consists of elations (Lemma 4.1 of [`solvable.md`](solvable.md)): Theorem E |
| Z₅ × Z₁₀ = P × ⟨z⟩ | by the type (a₁, …, a₆) of P (Proposition 2 of [`solvable.md`](solvable.md)): (4, 0, 0, 0, 0, 0) means one U_j consists of elations: Theorem E. (3, 1): Lemma 31. (2, 2), (2, 1, 1), (1, 1, 1, 1): §3 |

The list of groups is the standard one: P is Z₂₅ or Z₅², and an involution acts on Z₂₅ trivially or by inversion, on Z₅² as I, diag(1, −1) or −I.

## 2. Theorem E: an elation subgroup

**Theorem E.** Aut Π has no subgroup H of order 50 containing a group U of order 5 of (c, l)-elations. (So Z₅₀ and Z₅ × D₁₀ do not occur, and Z₅ × Z₁₀ is not of type (4, 0, 0, 0, 0, 0).)

**Model.** H̄ = H/U ≅ Z₁₀ = ⟨z̄⟩ × P/U. The point classes are the U-orbits off l (80; 4 on each line ≠ l through c), the line classes the U-orbits of lines not through c (80; 4 through each point of l ∖ {c}); H̄ acts freely on both (8 orbits each). A point class and a line class are either incident point by point or not at all. On each of the 4 orbit representatives m_a of lines through c, the four point classes form two z̄-pairs with base classes x̄_{a,1}, x̄_{a,2}; dually for the lines through the points R_{a′} of l. With T_ij = {s ∈ H̄ : s x̄_i I L̄_j}:

- (i) T_{(a,1),j} ⊔ T_{(a,2),j} is a transversal of ⟨z̄⟩ (a line class meets each line through c in one point class);
- (ii) T_{i,(a′,1)} ⊔ T_{i,(a′,2)} is a transversal of ⟨z̄⟩;
- (iii) in Z[H̄], Σ_j T_ij⁻¹ T_i′j = 20 δ_ii′ + 5(H̄ − ⟨z̄⟩) for i, i′ on the same m_a, and = 5H̄ otherwise.

The image under z̄ ↦ 1 (the "support", a subset S of Z₅ per cell) gives a Hadamard matrix of order 20 on which Z₅ acts freely (blocks [[S, Sᶜ], [Sᶜ, S]]); the image under z̄ ↦ −1 gives an 8 × 8 matrix F over Z[x]/(x⁵ − 1) with F F* = 20 I, whose entries have coefficients ±1 on the support and 0 off it.

**Computation.** Stage 1 (supports): with row 1 normalised by column operations to ({0}, {0}, {0, 1}, {0, 2}), there are 120,000 rows, 46 rows orthogonal to row 1 up to translation and complement, and **18 four-row support arrays** (three implementations agree; ordered triples 108,000 = 18 · 6 · 10³). Stage 2 (signs): for each of the 18, a search over sign vectors row by row, with the gauge (z̄-translations of rows and columns) fixed by a spanning forest. **No array in any of the 18 cases.** A second implementation (cyclic correlations in Z[x]/(x⁵ − 1), another gauge, stage 1 recounted from the definition) and a version without look-ahead give **identical numbers of nodes at every depth** for all 18 cases (at most 4 mutually compatible rows; 8 are needed).

**Controls.** Fourteen real configurations of the same shape (E(c, l) ∩ H = U × ⟨z⟩, H/(U⟨z⟩) free on the lines through c, two z̄-orbits on each such line) in PG(2, 8) (H̄ = Z₄, Z₂²) and PG(2, 16) (four abelian groups of order 8): the real arrays satisfy (i)–(iii), the supports satisfy the stage-1 equations, and the same search finds the real array (after gauge fixing) among its solutions.

*Second proof (Theorem E25).* Theorem E also follows from Theorem E25 of [`e25.md`](e25.md): U lies in the Sylow 5-subgroup P of H, which has order 25, and no subgroup of order 25 contains a non-identity elation. That proof uses only P (an array over P/U ≅ Z₅ instead of H/U ≅ Z₁₀) and different programs.

## 3. Z₅ × Z₁₀ without an elation subgroup

### 3.1 Model HQ

H = P × ⟨z⟩, P = Z₅², z a (c, l)-elation. Each U_j (j = 1..6) fixes 1 + 5a_j lines through c and 1 + 5a_j points of l (all fixed points of an element of order 5 lie on l, and the count of lines is the same by Proposition 2's argument), so the 20 lines ≠ l through c form 4 orbits of length 5 and U_j is the P-stabiliser of exactly a_j of them; **the same sequence occurs for the points of l ∖ {c}**.

Fix one orbit of lines through c, m₀ in it, W = H_{m₀} = U × ⟨z⟩ (a_U ≥ 1). Let x₁, x₂ represent the two W-orbits on m₀ ∖ {c}. Let R_b (b = 1..4) represent the orbits on l ∖ {c}, W′_b = H_{R_b}, and L_(b,1), L_(b,2) the two W′_b-orbits of lines ≠ l through R_b (these 8 lines represent the H-orbits of lines not through c). Put D_(ε,j) = {h ∈ H : h x_ε ∈ L_j}. Then

- (i) D_(1,j) ⊔ D_(2,j) is a transversal of W in H;
- (ii) D_(ε,(b,1)) ⊔ D_(ε,(b,2)) is a transversal of W′_b;
- (iii) Σ_j D_(ε,j)⁻¹ D_(ε′,j) = 20 δ_{εε′} + (H − W) in Z[H] (two points of m₀ are joined by m₀; any other two points by one line not through c);
- for a point x₃ on another orbit of lines through c: Σ_j D_(ε,j)⁻¹ D_(3,j) = H (ε = 1, 2), (ii) for x₃, and the differences inside each cell of row 3 are distinct and not in ⟨z⟩ (this weak form of the row-3 equation does not use the stabiliser of x₃'s line).

Sizes: each block b has |D_(1,(b,1))| + |D_(1,(b,2))| = 5 and Σ_j |D_(1,j)|² = 60, so two blocks have sizes (1, 4) and two (2, 3).

**Symmetries used.** Translation of a column pair (L_(b,1) → hL_(b,1), L_(b,2) → hwL_(b,2), w ∈ W′_b); W-translation of row 2 alone; exchange of β inside a block; permutation of blocks with the same W′_b; automorphisms of H fixing U (they act on the other five subgroups of order 5 as AGL(1, 5), sharply 2-transitively). So the sequence of subgroups at the four blocks, seen from an orbit with a_U = α, is unique for each type: (3,1) from α = 1: U, V, V, V; (2,2) from α = 2: U, U, V, V; (2,1,1) from α = 1: U, V, V, V′; (1,1,1,1) from α = 1: U, V, V′, V″. Every type contains an orbit with the α used here.

### 3.2 Lemma 31 (type (3, 1))

**Lemma 31.** Z₅ × Z₁₀ is not of type (3, 1, 0, 0, 0, 0).

*Proof.* Look from the orbit with a_U = 1; the blocks have stabilisers U, V, V, V (a_V = 3); take coordinates H = U ⊕ V ⊕ ⟨z⟩.
1. The 8 elements of (V × ⟨z⟩) ∖ ⟨z⟩ lie in H ∖ W, so by (iii) each occurs exactly once as a difference inside a cell of row 1.
2. In a V-block the two cells together form a transversal of V × ⟨z⟩, so no difference inside such a cell lies in V × ⟨z⟩. Hence all 8 come from the two cells A, B of the U-block.
3. A ⊔ B is a transversal of W = U × ⟨z⟩ (5 elements with distinct v-coordinates); the sizes are (1, 4) or (2, 3).
   - (1, 4): splitting the 4-cell by the U-coordinate λ, the number of ordered pairs with difference in V × ⟨z⟩ is 12, 6, 4, 2 or 0, never 8.
   - (2, 3): there are exactly 2 + 6 = 8 ordered pairs, so all differences lie in V × ⟨z⟩ (equal λ in each cell). The v-supports of A and B are a 2-subset of Z₅ and its complement; their v-differences are ±1 six times and ±2 twice (adjacent pair) or ±1 twice and ±2 six times. But each v ≠ 0 must occur exactly twice. Contradiction. ∎

Both programs of §3.3 confirm that there is no row 1 for this type. *Note (2026-12-24):* Theorem N1 of [`n1.md`](n1.md) gives another proof by hand: V (a_V = 3) commutes with the involution z.

### 3.3 The searches

**Program 1** (Python and C++, `code/order50/`). Row 1 at the level H̄ = H/U ≅ Z₁₀ (normal forms by column operations), lifted to H in the U-coordinate (`hq.py`, `hq_rows1.py`); row 2 by exact cover over the 40 cross items (`row2.cpp`); row 3 by exact cover over 100 cross items plus (ii) (`row3.cpp`).

| type (orbit) | rows 1 over H | rows 1 with a row 2 | pairs (row 1, row 2) | rows 3 |
|---|---|---|---|---|
| (3,1), α = 1 | 0 | — | — | — |
| (2,1,1), α = 1 (three orders of the blocks) | | 56 | 56 (one W-class of 10 each) | **0** |
| (1,1,1,1), α = 1 (three block orders) | | 40 | 40 (one W-class of 10 each) | **0** |
| (2,2), α = 2 | 23,040 | 1,136 | 2,944 (after fixing the W-translation of row 2) | **0** |

(For α = 1 there are 21,280 rows 1 in all; each row 1 with a row 2 has exactly one W-translation class of 10 rows 2.) Partial re-checks of program 1 by its author: a separate Python search for row 2 (`ver2.py`) on all 96 rows 1 with a row 2 and on every 25th row (940 rows: same solutions, same hashes), and a SAT encoding of row 3 (`ver3.py`, CaDiCaL) giving UNSAT for all 96 α = 1 pairs.

**Program 2** (Rust, `code/order50/independent/`, written without reading program 1). Directly over H: half-blocks (A, B) enumerated up to column translation, row 1 as an exact cover of the 40 differences H ∖ W by meet-in-the-middle over blocks 2 + 2; rows 1 reduced by the symmetries of §3.1 (sum of orbit sizes = number of rows 1, checked); row 2 by enumerating completions block by block and an 80-bit meet-in-the-middle (40 own differences + 40 cross items); row 3 by depth-first exact cover over 120 items. Every solution found is re-checked by a separate function counting group-ring coefficients from the definition.

| type (orbit) | rows 1 (up to column translation) | symmetry group | representatives | with a row 2 | pairs | rows 3 |
|---|---|---|---|---|---|---|
| (3,1), α = 1 | **0** | | | | | |
| (2,2), α = 2 | 757,760 | 1024 | 746 | 52 | 134 | **0** |
| (2,1,1), α = 1 | 224,256 | 128 | 1,752 | 14 | 14 | **0** |
| (1,1,1,1), α = 1 | 214,016 | 128 | 1,672 | 10 | 10 | **0** |

Comparison: up to column translation, program 2 has 1,792 = 56 · 32 and 1,280 = 40 · 32 rows 1 with a row 2 for (2,1,1) and (1,1,1,1), the same ratio 32 for both types (program 1 divides by a further symmetry of order 32); each such row 1 has one W-class of rows 2 in both programs. The final count 0 agrees for every type.

**Controls.** PG(2, 8): all 294 abelian groups of order 8 fixing a flag, semiregular off the axis, with stabilisers of order 4 on the lines through c and the points of l (the same 4 blocks × 2 rows shape); 100 real arrays were built from them. In all 100, the real rows 1, 2, 3 satisfy the equations and are found by program 2 along the same path as for n = 20 (after normalisation); there are 384 rows 3 in each case. Program 1 was checked on 16 + 12 PG(2, 8) configurations in the same way. *Limitation:* in a Desarguesian plane every stabiliser of a line through c equals H ∩ E(c, l), so the V-blocks (W′_b ≠ W) have no positive control; this part rests on the hand derivation and on the definition-based checking functions.

## 4. Proof of Theorem 50

By §1 the only groups not removed by hand are Z₅₀, Z₅ × D₁₀ and Z₅ × Z₁₀; Theorem E removes the first two and the type (4, 0, 0, 0, 0, 0) of the third; Lemma 31 removes type (3, 1); §3 removes (2, 2), (2, 1, 1), (1, 1, 1, 1). These are all the types allowed by Proposition 2. ∎

*Remark.* An earlier search over H/⟨z⟩ ("sub50u", without condition (ii)) did not finish for Z₅ × Z₁₀; it is not used. The 2,411 partial arrays it had produced all violate (ii).
