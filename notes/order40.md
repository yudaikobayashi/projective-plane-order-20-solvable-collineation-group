# No {2, 5}-subgroup of order 40

**Theorem 40.** Let Π be a projective plane of order 20. Then Aut Π has no subgroup of order 40.

With Theorem 50 of [`order50.md`](order50.md), a {2, 5}-subgroup has order ≤ 25, and **either Aut Π ≅ Z₁₉ or |Aut Π| ≤ 27**.

| part | method |
|---|---|
| the four groups and a_τ ∈ {0, 2, 4} (§1) | by hand ([`order4.md`](order4.md) §4) |
| Proposition 40a: a_τ ≠ 2 | by hand ([`order48.md`](order48.md) §5) |
| Proposition 40c: τ is not an elation (a_τ ≠ 4), §3 | by hand (model) + computer, two independent programs (C++; Rust with another split); the number of rows compatible with row 1 also in Python (two scripts) |
| Proposition 40b: Z₂ × Dic₅ with a_τ = 0 (§2) | by hand (model) + computer, two independent programs (C++; Rust clique search) |
| Proposition 40d: Z₂ × Z₂₀ with a_τ = 0 (§2) | by hand (model) + computer, two independent programs (C++; Rust clique search), both completed on all representatives |

## 1. The groups

Let H ≤ Aut Π have order 40. By Theorem C of [`order4.md`](order4.md) the Sylow 2-subgroup is S ≅ Z₄ × Z₂ (the only possible group of order 8); the Sylow 5-subgroup ⟨τ⟩ is normal (Theorem 4 of [`solvable.md`](solvable.md)). S acts on ⟨τ⟩ through a homomorphism S → Aut Z₅ ≅ Z₄. Up to Aut S the kernel is S, Ω = Ω₁(S) ≅ Z₂², a cyclic subgroup of order 4 (the two such subgroups are exchanged by Aut S), or a subgroup of order 2 with cyclic quotient (two of them, exchanged by Aut S; the third subgroup of order 2 is the square of the elements of order 4 and has quotient Z₂²). This gives four groups: Z₂ × Z₂₀ (trivial action), Z₂ × Dic₅ (kernel Ω), Z₄ × D₁₀ (kernel cyclic of order 4) and Z₂ × F₂₀ (kernel of order 2). By Corollary A2 of [`order4.md`](order4.md), H fixes a flag (c, l), its involutions are (c, l)-elations, and H is semiregular on the points off l and on the lines not through c; τ fixes 1 + 5a_τ points with a_τ ∈ {0, 2, 4} ([`order4.md`](order4.md) §4, since |S/Ω| = 2). In Z₄ × D₁₀ and Z₂ × F₂₀ an involution inverts τ, so τ is an elation (a_τ = 4, Lemma 4.1 of [`solvable.md`](solvable.md)).

| group | a_τ = 0 | a_τ = 2 | a_τ = 4 |
|---|---|---|---|
| Z₂ × Z₂₀ | Proposition 40d | Proposition 40a | Proposition 40c |
| Z₂ × Dic₅ | Proposition 40b | Proposition 40a | Proposition 40c |
| Z₄ × D₁₀, Z₂ × F₂₀ | — | — | Proposition 40c |

## 2. a_τ = 0: the quotient by Ω

**Model** (as in §2 of [`order48.md`](order48.md)). In Z₂ × Z₂₀ and Z₂ × Dic₅ the group Ω ≅ Z₂² consists of 1 and the three involutions of H, so it is a normal group of (c, l)-elations. Its point orbits off l (point classes, 5 on each line ≠ l through c) and its orbits of lines not through c (line classes, 5 through each point ≠ c of l) form a symmetric transversal design STD₄[20; 5]:
- for each line m ≠ l through c and each R ∈ l ∖ {c}, joining with R is a bijection β_{m,R} from the 5 point classes on m to the 5 line classes through R;
- two point classes on different lines through c are joined by 16 different lines, an Ω-invariant set, so they share exactly 4 line classes; two point classes on one line through c share none;
- dually, two line classes through different points of l meet in 16 different points off l, so they share exactly 4 point classes (the **dual condition**).

K = H/Ω has order 10 (Z₁₀ or D₁₀). K is semiregular on l ∖ {c}: an element of order 5 fixes no point of l ∖ {c} (a_τ = 0), and an element of K of even order has a power that is the image of an element of order 4 of H, which fixes no point of l ∖ {c} (Theorem C6 of [`order4.md`](order4.md)). Dually K is semiregular on the 20 lines ≠ l through c (τ fixes only the line l). So K has two regular orbits on the lines ≠ l through c and two on l ∖ {c}; K is free on the 100 point classes and on the 100 line classes (H is semiregular off l and on the lines not through c).

Choose a line m_o in each orbit of lines (o = 1, 2), its point classes X_{o,i} (i = 0, …, 4; the 10 **levels**), a point R_r in each orbit on l (r = 1, 2), and the line classes Y_{r,j} (j = 0, …, 4) through R_r. For a level (o, i) and a **slot** (r, k) (k ∈ K, the point kR_r; 20 slots) define A_{o,i}(r, k) = j if the line class through kR_r that meets X_{o,i} is kY_{r,j}. For fixed o, r, k the map i ↦ j is a bijection. The point classes X_{o,i} and uX_{o′,i′} (u ∈ K) lie on different lines through c unless o = o′ and u = 1, and their common line classes are counted by

  E_u((o, i), (o′, i′)) = #{(r, k) : A_{o,i}(r, k) = A_{o′,i′}(r, u⁻¹k)}.

So the condition is: **E_u = 4 for all u ≠ 1 when o = o′ (and E₁ = 0 for i ≠ i′), and E_u = 4 for all u when o ≠ o′.** In terms of the blocks D_{r,j} = {k : A(r, k) = j} of a level, E_u = Σ_{r,j} |D_{r,j} ∩ uD′_{r,j}|. If no array with 10 levels exists, H does not occur.

### 2.1 Program 1 (C++, `kstd.cpp`, `kstd10.cpp`; `dualcheck.py` in Python)

Rows (one level) up to the symmetries; the first row is the least one. For one orbit (5 levels) a row-by-row depth-first search; then extension to 10 levels with the dual condition used for pruning.
- **K = D₁₀ (Z₂ × Dic₅):** 57,340 partitions per l-orbit with self-condition ≤ 4, 200 representatives of row 1. With 5 levels there are 2,472 arrays (from the representatives numbered 195–198; `kstd_d10a0.log`): one orbit alone gives no contradiction. 192 of them (all from representative 198) satisfy the dual condition and none has a sixth row (`kstd10_d10a0_198_199.log`); representatives 195–197 die at row 4 with the dual condition (`kstd10_d10a0_195_198.log`). **No array with 10 levels.**
- **K = Z₁₀ (Z₂ × Z₂₀):** 69,380 partitions, 5,798 representatives; with the dual condition 2,112 five-level arrays (768 + 1,344, on 61 representatives), none with a sixth level (see §2.3). **No array with 10 levels.**

### 2.2 Program 2 (Rust, `code/order40/independent/`, written without reading program 1)

Rows as pairs of partitions of K (one per l-orbit) with the self-condition; canonical form under k ↦ a φ(k) b_r (φ ∈ Aut K), exchange of the two l-orbits and relabelling; the least row is put first. All labelled rows compatible with the first row are generated by merging sorted share-vectors, and **the 10 levels are found as one clique problem** (4 more levels in the first orbit, 5 in the second), not through 5-level arrays. Every array found is checked by a separate function (main and dual conditions).
- **D₁₀:** 57,340 partitions (same as program 1), 707,250 rows, **198 representatives** (a larger symmetry group than program 1's 200). With one orbit (5 levels) 77 arrays (on 4 representatives), with 10 levels **0**.
- **Z₁₀:** 69,380 partitions (same), 4,577,250 rows, **5,761 representatives**, all completed. With 5 levels 218 arrays on 73 representatives, with 10 levels **0**.

### 2.3 Logs of program 1 for Z₁₀

The C++ run has completed all 5,798 representatives (2026-12-26). The logs are `kstd10_z10a0_0_2899.log`, `kstd10_z10a0_2899_5798.log` (up to representative 4,710, where the run was interrupted) and `kstd10_z10a0_2899_5798_resumed.log` (resumed from the checkpoint; its last lines give the totals of the range) in [`code/order40/`](../code/order40/). Each representative with a five-level array has a line `rep …: rows5=… rows6=0 …` in these logs; the 61 lines add up to 2,112 five-level arrays, and rows6 = 0 in every line.

### 2.4 Controls

PG(2, 16) with Ω ≅ Z₂² of elations and K ≅ Z₂² (H = {(x, y) ↦ (x + α, y + θαx + γ) : α ∈ F₄, γ ∈ θF₄}): the real 16 × 16 array satisfies the main and dual conditions (shares counted geometrically agree with the formula), and program 2 finds arrays of this kind (44,091 before it was stopped). Program 1 was checked with planted arrays (3/3 for z10a0, d10a0). The numbers of partitions and of rows (57,340 and 707,250 for D₁₀; 69,380 and 4,577,250 for Z₁₀; 10,056,600,000 and 64,301,400,000 labelled rows) were counted again by a third script written from the model alone (`audit_checks.py`).

## 3. a_τ = 4: τ is an elation (Proposition 40c)

**Model** (as [`order4.md`](order4.md) §5 with |S| = 8). τ fixes l pointwise and no point off l, so N = ⟨τ⟩ ⊴ H consists of (c, l)-elations. A point class is an N-orbit of points off l (5 points on a line through c), a line class an N-orbit of lines not through c (5 lines through a point of l); there are 80 of each, and S = H/N ≅ Z₄ × Z₂ acts freely on both (10 orbits each). A point class and a line class are incident (each point of the first on exactly one line of the second) or not. S/Ω is semiregular on the lines ≠ l through c and Ω fixes them, so an S-orbit of point classes consists of the 4 classes Ωx̄ on a line m and the 4 classes sΩx̄ on sm (s ∈ S ∖ Ω). A line class through R ∈ l ∖ {c} meets m in the 5 points of exactly one point class. Hence, for base classes x̄_i, L̄_j (i, j = 1, …, 10), T_ij = {g ∈ S : g x̄_i I L̄_j} is a transversal of Ω (two elements {w, s w′}, w, w′ ∈ Ω). The coefficient of g in Σ_j T_ij⁻¹ T_i′j is the number of line classes incident with x̄_i and g x̄_i′; two point classes on different lines through c have 5 common line classes (25 joining lines, 5 in each class), two different classes on one line have none, and a class has 20 line classes. So
Σ_j T_ij⁻¹ T_i′j = 5S (i ≠ i′), Σ_j T_ij⁻¹ T_ij = 20 + 5(S − Ω).
This is common to all four groups (the action of S on τ does not enter). With v_j = w_j w′_j, the second equation for a row says that v_j ∈ ⟨s²⟩ for exactly 5 of the 10 columns. Translating the columns (L̄_j ↦ hL̄_j) and permuting them, row 1 is unique: five cells {1, s} and five cells {1, st} (S = ⟨s⟩ × ⟨t⟩).

**Program 1** (C++, `s8.cpp`): all 27,659,576 rows compatible with row 1 (first cell normalised by a translation of the row; also counted in Python, by characters in `check_s8.py` and by group-ring coefficients in `audit_checks.py`), 551 classes of row 2 (row 2 is the row of the least class), and in each class a maximum clique of mutually compatible rows: at most 6 rows (10 needed). **No array.**

**Program 2** (Rust, `s8i.rs`, other split): first the projection to S/⟨a²⟩ ≅ Z₂² (the "f-layer", two Hadamard-type conditions), generated with a chain of stabilisers: 4 complete f-layers, all equivalent (explicit maps found), so one class. Then the e-layer (two complex character conditions) for that class: 256 choices of e′ in row 1, 3,528–4,178 candidates per row, clique search with forward checking: nodes 256, 903,168, 27,529,632, 12,056 at 1–4 rows, **none at 5 rows; no array**. The number of rows compatible with row 1, counted by group-ring coefficients, is 221,276,608 = 8 · 27,659,576 (program 1's count, before normalising the first cell).

**Controls.** PG(2, 16) (n = 16, an 8 × 8 array over Z₄ × Z₂ from u: (x, y) ↦ (x + 1, y + x), b: y ↦ y + θ and N = translations by ⟨θ², θ³⟩): the real array satisfies the group-ring equations, and program 2 with m = 8 finds more than 250,000 arrays, all re-checked. Program 1 with m = 8 (`mk_m8.py` rewrites the constants of `s8.cpp`; the same search path): 222,233 rows compatible with row 1 (the Python count, 1,777,864 / 8), 132 classes of row 2, and complete arrays of 8 rows in 43 classes (`s8_m8.log`).

## 4. Proof of Theorem 40

By §1 and Proposition 40a, a_τ ∈ {0, 4}. a_τ = 4 is impossible by Proposition 40c (all four groups). a_τ = 0 occurs only for Z₂ × Z₂₀ and Z₂ × Dic₅ (in the other two τ is an elation), and is impossible by Propositions 40d and 40b. ∎
