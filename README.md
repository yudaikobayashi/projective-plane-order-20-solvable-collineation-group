# The collineation group of a projective plane of order 20 is solvable

**Main result.** Let Π be a projective plane of order 20 (whether one exists is open). Then **Aut Π is solvable**, and

- **either Aut Π ≅ Z₁₉, or 19 ∤ |Aut Π| and |Aut Π| ≤ 27.**
- **If 7 divides |Aut Π|, then Aut Π is Z₇, D₁₄, Z₂₁ or F₂₁, so |Aut Π| ≤ 21.** ([`notes/z3xf21.md`](notes/z3xf21.md), Corollary Z, leaves these and F₄₂; **there is no collineation group F₄₂ = Z₇ ⋊ Z₆**, [`notes/f42.md`](notes/f42.md), Theorem F42: by hand + computer, two independent programs, 92%.) *Correction (2026-12-23):* earlier versions said that Janko–van Trung 1980 excludes F₄₂. That was a misreading: their "Frobenius group of order 42" is D₄₂ (ρ of order 21 and an involution inverting it), the same group as in our Theorem D′. F₄₂ is now excluded by Theorem F42, by their method.

- **A collineation of order 4 fixes exactly one point; there is no collineation of order 8, no Q₈ (hence no SL(2, 3)), and no {2, 5}-subgroup of order 80.** A Sylow 2-subgroup is 1, Z₂, Z₄, Z₂², Z₄ × Z₂, Z₄ × Z₄ or Z₄ ⋊ Z₄. ([`notes/order4.md`](notes/order4.md): Lemma B and Theorem C by hand, 96%; Theorem 80 by hand + computer, two or three independent programs, 95%.)
- **There is no collineation group Z₁₀ × Z₁₀**, so a {2, 5}-subgroup of order 100 has Sylow 2-subgroup Z₄. ([`notes/z10.md`](notes/z10.md), Theorem Z10: by hand + computer, three independent programs, 93%.) **If it has a subgroup of order 5 consisting of elations, there is a contradiction**, so there is no Z₁₀₀, Dic₂₅, Z₅ × F₂₀ or Z₅² ⋊ Z₄ with s ↦ diag(−1, 2). ([`notes/order100.md`](notes/order100.md), Proposition 100b: by hand + computer, two independent programs, 93%.)
- **There is no collineation group (Z₄ × Z₄) ⋊ Z₃ and no collineation group of order 36**, so a {2, 3}-subgroup has order ≤ 27. ([`notes/order48.md`](notes/order48.md), Theorem 48, and [`notes/order36.md`](notes/order36.md), Theorem 36: by hand + computer, two independent programs each, 90%.)
- **There is no subgroup of order 100 with Sylow 2-subgroup Z₄** (with or without an elation subgroup), so there is no {2, 5}-subgroup of order 100. ([`notes/h100c.md`](notes/h100c.md), Theorem H100c: the stabiliser W of a line through the fixed centre gives a two-row array over H that does not exist; by hand + computer, two independent programs, 90%.)
- **There is no subgroup of order 50 and no subgroup of order 40**, so a {2, 5}-subgroup has order ≤ 25 and **|Aut Π| ≤ 27 unless Aut Π ≅ Z₁₉.** ([`notes/order50.md`](notes/order50.md), Theorem 50: D₅₀ and Z₅² ⋊ Z₂ by hand, an elation subgroup by an array over H/U, Z₅ × Z₁₀ by its type (one type by hand, three by an array over H); [`notes/order40.md`](notes/order40.md), Theorem 40: a_τ = 2 by hand, a_τ = 4 and a_τ = 0 by arrays over Z₄ × Z₂ and over the quotient STD₄[20; 5]; by hand + computer, two independent programs each, 88% and 86%.)
- **There is no collineation of order 25, and no subgroup of order 25 contains an elation**, so a Sylow 5-subgroup is 1, Z₅ or Z₅², and a subgroup Z₅² contains no elation and is of type (3, 1), (2, 2), (2, 1, 1) or (1, 1, 1, 1). This also gives a second proof of Theorem E of [`notes/order50.md`](notes/order50.md) and of the elation cases of Propositions 100a and 100b; the bound 27 is not changed. ([`notes/e25.md`](notes/e25.md), Theorem E25: P/U ≅ Z₅ acts freely on the quotient STD₅[20; 4], giving a 4 × 4 array of S₄-valued blocks; 50,483 classes of row 1, 4,315 two-row arrays, no third row; by hand + computer, two independent programs, 93%.)
- **An element τ of order 5 with 16 fixed points (a_τ = 3) commutes with no involution**, so Z₁₀ and Z₂ × Z₁₀ have a_τ ∈ {0, 1, 2, 4}, the normaliser of ⟨τ⟩ has odd order, and **if a_τ = 3 for some τ, then Aut Π ≅ Z₅ or Aut Π ≅ Z₅² of type (3, 1)**; the bound 27 is not changed. ([`notes/n1.md`](notes/n1.md), Theorem N1: the point orbits on the non-fixed lines through c_τ and the line orbits through the non-fixed points of l_τ give a 10 × 10 matrix P = 3Π₁ + 2Π₂, and the signs at the 15 other fixed points cannot have the inner products it forces; by hand, derived twice independently, controls in PG(2, 16), 97%.)

In particular |Aut Π| ≤ 27 for every plane of order 20 with Aut Π ≇ Z₁₉. ([`notes/solvable.md`](notes/solvable.md), Theorems A and B, with [`notes/h100c.md`](notes/h100c.md) for the step from 100 to 50 and [`notes/order50.md`](notes/order50.md), [`notes/order40.md`](notes/order40.md) for the step from 50 to 27.) The case 19 | |Aut Π| is the main theorem of [projective-plane-order-20-collineation-19](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19): a collineation of order 19 forces Aut Π ≅ Z₁₉, whether it is a homology or fixes a triangle. Kramer 1985 (no homology of order 19, by computer) is not used.

More precisely, |Aut Π| divides 2⁴·3³·5²·7·19, 15 ∤ |Aut Π|, and one of the following holds:

| case | Aut Π |
|---|---|
| 7 divides the order | Z₇, D₁₄, Z₂₁ or F₂₁ (order ≤ 21). There is no F₄₂ (Theorem F42), no D₄₂ (Theorem D′; also Janko–van Trung 1980, Theorem B), no Z₃ × F₂₁ and no group of order 126 |
| 19 divides the order | Aut Π ≅ Z₁₉ (triangle type and homology alike) |
| a {2,3}-group | order ≤ 27; there is no group of order 36, no (Z₄ × Z₄) ⋊ Z₃, no Z₃ × Z₂², no D₈, no 2O, no Q₈ and no SL(2, 3) |
| a {2,5}-group | order divides 400 and is not 400, 200, 100, 80, 50 or 40, so ≤ 25; the Sylow 5-subgroup is normal; there is no element of order 25, and a subgroup Z₅² contains no elation (Theorem E25); an element of order 5 with a_τ = 3 commutes with no involution, so then Aut Π is Z₅ or Z₅² of type (3, 1) (Theorem N1) |

The results on collineations of order 19 (the normaliser of a collineation of order 19, no D19, B, A1, A7, a homology of order 19 forces Aut Π ≅ Z₁₉) are in [projective-plane-order-20-collineation-19](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19). They are linked below where they are used.

| ingredient | where | method | confidence |
|---|---|---|---|
| Sylow bounds: \|Aut Π\| divides 2⁴·3³·5²·7·19 | [`sylow.md`](notes/sylow.md) | by hand | 90% |
| no non-abelian simple subgroup; non-solvable ⇒ contains SL(2,5) | [`nonsolvable.md`](notes/nonsolvable.md) | by hand, CFSG | 93%, 90% |
| no SL(2,5) | [`sl25.md`](notes/sl25.md), [`code/sl25/`](code/sl25/) | by hand (computer check agrees) | 95% |
| Aut Π solvable | [`solvable.md`](notes/solvable.md) | the three rows above | 90% |
| order 7 ⇒ \|Aut Π\| divides 126 | [`order7.md`](notes/order7.md) | by hand + computer (H7) | 90% |
| homology of order 19 is normal; \|Aut Π\| divides 20520 | [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md) | by hand; the bound uses H7 | 90% |
| homology of order 19 ⇒ Aut Π ≅ Z₁₉ (Theorem H: a polarity inverting ψ, \|Aut Π\| divides 342, then no element of order 3 and no involution commuting with ψ) | [`homology19_group.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19_group.md) | by hand + computer (two implementations) | 88% |
| H7: no homology of order 19 commutes with an element of order 7 | [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md), [`code/z133/`](code/z133/) | computer, two independent programs | 97% |
| order 19 triangle type: no inverting involution (D19) | [`d19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/d19.md), [`code/d19/`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/tree/main/code/d19/) | Theorem D by hand + computer | 98% |
| order 19 triangle type: no type B, A1, A7 (Theorem T3), hence Aut Π ≅ Z₁₉ (Theorem 8) | [`order3.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order3.md), [`order19_normalizer.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order19_normalizer.md) | computer, two programs for each type | 92% |
| no D₈ (all n ≡ 4 mod 8, non-square), via the parity of the number of orbits; at most 3 involutions in a 2-group | [`parity.md`](notes/parity.md) | by hand | 96% (n = 20) |
| parity of character multiplicities (Lemma Q\*); no Z₃ × Z₂²; {2,3}-groups of order ≤ 48; order 126 only for (Z₇ × Z₃) ⋊ Z₆ | [`charparity.md`](notes/charparity.md) | by hand (computer controls) | 95% (Q\*, Theorem 11), 93% (corollaries) |
| {2,3}-, {2,5}-groups, no element of order 15, the case distinction of Theorem B | [`solvable.md`](notes/solvable.md) | by hand (the bounds use the computer results below) | 88% (Theorem B as a whole) |
| no subgroup of order 400 (bound ≤ 400 → ≤ 200): if 25 divides \|H\| for a {2,5}-group H, all involutions are (c, l)-elations and H is semiregular off l; for \|H\| = 400 the (20, 20, 20, 1) relative difference set has a contradiction in every case (396 cases) | [`order400.md`](notes/order400.md), [`code/order400/`](code/order400/) | by hand + computer, two independent programs | 95% |
| no {2,5}-subgroup of order 200 (bound ≤ 200 → ≤ 100): the Sylow 2-subgroup must be Z₄ × Z₂, and one line orbit already has a contradiction in every case (28 group cases, 361 inputs) | [`order200.md`](notes/order200.md), [`code/order200/`](code/order200/) | by hand + computer, two independent programs | 95% |
| discriminant conditions on character components (Lemmas Q2, Q3; other primes); subgroups of order 16 are Z₁₆, Q₁₆, Z₄ × Z₄ or Z₄ ⋊ Z₄; point stabilisers in 2-groups with one centre have order ≤ 4 (Lemma 16.1); **no 2O**; shape of {2,5}-groups of order 80 | [`charparity2.md`](notes/charparity2.md), [`code/charparity2/`](code/charparity2/) | by hand (computer controls; groups of order 16 and the shapes of 2O re-checked by computer) | Q2 95%, Q3 93%, order 16 90%, Lemma 16.1 97%, no 2O 95%, other primes 90%, order 80 92% |
| a collineation of order 4 fixes one point (Lemma B: for n ≡ 4 mod 8, if u² is an elation, u fixes at most 2 points of the axis other than the centre); no element of order 8, no Q₈, no SL(2, 3); Sylow 2-subgroups (Theorem C) | [`order4.md`](notes/order4.md) | by hand (PG(2, 4) and PG(2, 16) controls) | 96% |
| no {2, 5}-subgroup of order 80 (Theorem 80): a_τ = 4 and a_τ = 0 each reduce to an array over a group of order 16 or 20 that cannot be completed; order 100 with Sylow 2-subgroup Z₂² and an elation subgroup (Proposition 100a) | [`order4.md`](notes/order4.md), [`code/order4/`](code/order4/) | by hand + computer, two or three independent programs (Z₄ ⋊ Z₄ also by hand) | 95% |
| no Z₁₀ × Z₁₀ (Theorem Z10): H/Ω acts on a 4 × 4 array of transversals in Z₅²; 59 classes of row 1; 56 have at most 2 rows, the 4-row arrays of the other 3 (4,500,000) all fail the column conditions | [`z10.md`](notes/z10.md), [`code/z10/`](code/z10/) | by hand + computer, three independent programs (C, C++ and Rust, different splits; a second, type-based method) | 93% |
| order 100, Sylow 2-subgroup Z₄, an elation subgroup U (Proposition 100b): an array over H/U (Z₂₀ or Dic₅); for Dic₅ no ±1 pair on D₁₀ (by hand), for Z₂₀ the two pairs of rows are incompatible | [`order100.md`](notes/order100.md), [`code/order100/`](code/order100/) | by hand + computer, two independent programs (Python and C++, different decompositions); controls PG(2, 4), PG(2, 8) | 93% |
| no subgroup of order 100 with Sylow 2-subgroup Z₄ (Theorem H100c): W = stabiliser of a line through c (order 10, contains all involutions); the points on one orbit of such lines and all lines not through c give a 2 × 4 array of transversals of W; 9 pairs (H, W), none has such an array | [`h100c.md`](notes/h100c.md), [`code/h100c/`](code/h100c/) | by hand + computer, two independent programs (C++ over H/⟨z⟩ and Rust over H, different splits; a third program for the second step); controls PG(2, 4), PG(2, 8) | 90% |
| no (Z₄ × Z₄) ⋊ Z₃ (Theorem 48), so {2,3}-groups have order ≤ 36: the quotient by Ω ≅ Z₂² of elations is a symmetric transversal design STD₄[20; 5] with A₄ acting; one regular orbit of lines through the centre gives a 5 × 20 array with E_u = 4; there are at most 3 rows. Also a_τ ≠ 2 in order 40 (Proposition 40a, by hand) | [`order48.md`](notes/order48.md), [`code/order48/`](code/order48/) | by hand + computer, two independent programs (C++ and Rust, different normal forms); control PG(2, 16) | 90% (Proposition 40a: 95%) |
| no subgroup of order 50 (Theorem 50): D₅₀ and Z₅² ⋊ Z₂ (−I) by hand; with an elation subgroup U (Z₅₀, Z₅ × D₁₀, type (4,0,…) of Z₅ × Z₁₀; Theorem E) an 8 × 8 array over H/U ≅ Z₁₀ with 18 support classes and no signs; Z₅ × Z₁₀ of type (3,1) by hand (Lemma 31), of types (2,2), (2,1,1), (1,1,1,1) no third row of the array over H | [`order50.md`](notes/order50.md), [`code/order50/`](code/order50/) | by hand + computer; for the types two independent programs (Python/C++ over H/U lifted, Rust over H; different splits); Theorem E three implementations by one author; controls PG(2, 8), PG(2, 16) | 88% |
| no subgroup of order 40 (Theorem 40): a_τ ≠ 2 by hand (Proposition 40a); a_τ = 4 (all four groups) no 10 × 10 array over Z₄ × Z₂; a_τ = 0 (Z₂ × Dic₅, Z₂ × Z₂₀) no 10-level array of the quotient STD₄[20; 5] with K = D₁₀, Z₁₀ | [`order40.md`](notes/order40.md), [`code/order40/`](code/order40/) | by hand + computer, two independent programs (C++ and Rust, different splits; for Z₂ × Z₂₀ the C++ run was about 60% done, the Rust run complete); controls PG(2, 16) | 86% |
| no subgroup of order 25 containing an elation (Theorem E25), hence no collineation of order 25 and no Z₅² of type (4, 0, 0, 0, 0, 0): P/U ≅ Z₅ acts freely on the quotient STD₅[20; 4] (for Z₅² by Bruck's bound and fixed-point counts, without the type theory); a 4 × 4 array of blocks Z₅ → S₄; 50,483 classes of row 1, 109 with a row 2 (4,315 arrays), no row 3. Also a second proof of Theorem E and of the elation cases of Propositions 100a and 100b | [`e25.md`](notes/e25.md), [`code/e25/`](code/e25/) | by hand + computer, two independent programs (C++ and Rust, different splits; Python re-checks); controls PG(2, 8), PG(2, 16) with h = 2 and h = 4 | 93% |
| an element τ of order 5 with a_τ = 3 commutes with no involution (Theorem N1), so Z₁₀ and Z₂ × Z₁₀ have a_τ ∈ {0, 1, 2, 4} and a_τ = 3 forces Aut Π ≅ Z₅ or Z₅² of type (3, 1): t is a (c, l)-elation, ⟨τ, t⟩ is semiregular off l; 10 point orbits X_i on the non-fixed lines through c, 10 line orbits through the non-fixed points of l; P = 3Π₁ + 2Π₂ (row and column sums 5, square sums 13), and the signs ε_i ∈ {±1}¹⁵ at the other fixed points would need ε_i · ε_{i′} ∈ {−11, 1} along the cycles of σ = π₂⁻¹π₁, which is impossible. Also a second proof of Lemma 31 of order50.md | [`n1.md`](notes/n1.md), [`code/n1/`](code/n1/) | by hand, derived twice independently (computer controls in PG(2, 16), two independent programs) | 97% |
| no collineation group of order 36 (Theorem 36), so {2,3}-groups have order ≤ 27: H = M ⋊ ⟨u⟩ with M of order 9 fixing a Fano subplane and t = u² a central elation; K = H/⟨t⟩ (order 18) acts on the quotient STD₂[20; 10]; the orbit array is projected to 1, K/M̄ ≅ Z₂ and K/Z ∈ {Z₆, S₃}; 320 classes at the second stage, none lifts to the third | [`order36.md`](notes/order36.md), [`code/order36/`](code/order36/) | by hand + computer, two independent programs (C++ and Rust, different normal forms); control PG(2, 8) | 90% |
| no Z₃ × F₂₁ (Theorem Z): the orbit array of Z₂₁ with ψ of Fano type; row 0 has 32 classes; 31 give a contradiction by exhaustive search; the last one contains a subplane of order 4 (the equality case n = m² + m) and is removed by hand lemmas (transversal spreads at line points) plus the full enumeration of the free design (30420 solutions) | [`z3xf21.md`](notes/z3xf21.md), [`code/z3xf21/`](code/z3xf21/) | by hand + computer; one program family for the 31 classes (no independent second implementation), two implementations for the last step; an independent direct search of the last class is in progress | 85% |
| no D₄₂, hence no group of order 126 (Theorem D′) | [`solvable.md`](notes/solvable.md) §8; proof in [projective-planes-dihedral-groups-hadamard-designs](https://github.com/yudaikobayashi/projective-planes-dihedral-groups-hadamard-designs) | by hand + computer, two independent programs | 94% |
| no F₄₂ = Z₇ ⋊ Z₆ (Theorem F42), so the order-7 case has order ≤ 21: the elation t = κ³ (centre c, axis Pc) and ψ = κ² of Fano type; the 19 lines through c are t-invariant and fall into 1 + 6 ψ-orbits; "r and τ^k r′ meet once" leaves no completion after 4 orbits (Janko–van Trung's method for D₄₂, moved to F₄₂) | [`f42.md`](notes/f42.md), [`code/f42/`](code/f42/) | by hand + computer, two independent programs (C++ depth-first search; SAT and a Rust clique search, different formulations); controls PG(2, 8), PG(2, 32) | 92% |
| homology of order 19: \|Aut Π\| ≤ 760 by the methods of these notes (Corollary 6′); superseded by Theorem H | [`solvable.md`](notes/solvable.md) §6 | by hand, from Proposition 6 and Corollary 11.3 | as those |

**What the results rely on.** Published results: Ghinelli–Jungnickel 2003, Theorem 5.7(c) (read by us); Hall's first multiplier theorem (order 421); Baer's theorems on involutions and on the absolute points of a polarity (the latter only for the homology case); Bruck's bound m² ≤ n for subplanes; the classification of finite simple groups (CFSG: the list of simple groups whose order divides 2⁴·3³·5²·7·19), with standard facts on small groups (subgroups, Schur multipliers, the stability-group theorem). Computer results: H7 (for the order-7 case and the homology case), the D19, B, A1 and A7 searches (only for the triangle-type case), the two searches of Theorem H (only for the homology case), the order-400 and order-200 searches (only for the bound 100 instead of 400 for {2,5}-groups) the D₄₂ search of Theorem D′ (only for the bound 63 instead of 126 in the order-7 case) the searches of Theorem Z (only for the bound 42 instead of 63 in the order-7 case), the searches of Theorem F42 (only for the bound 21 instead of 42 in the order-7 case) and the searches of Theorem 80, Propositions 100a and 100b and Theorems Z10 and H100c (only for removing groups of order 80 and 100, that is, for the bound 50 instead of 100 for {2,5}-groups; Theorem C is by hand), the searches of Theorems 48 and 36 (only for the bound 27 instead of 48 for {2,3}-groups), and the searches of Theorems 50 and 40 (only for the bound 25 instead of 50 for {2,5}-groups, hence 27 instead of 50 overall). The searches of Theorem E25 are not used for any bound: they are used only for the absence of collineations of order 25 and of elations in subgroups of order 25, and for the second proof of Theorem E and of the elation cases of Propositions 100a and 100b. Janko–van Trung 1980 is not used (their Theorem B is no D₄₂, which is our Theorem D′). Kramer 1985, Cigić 1985 and Gordon 1994 are not used.

**Sylow structure** ([`notes/sylow.md`](notes/sylow.md), by hand, Theorem S). For every projective plane Π of order 20:

- |Aut Π| divides 2⁴ · 3³ · 5² · 7 · 19 = 1,436,400;
- there is no collineation of order 17 (a new proof; Cigić 1985 proved this earlier);
- the Sylow 3-subgroup is 1, Z₃, Z₉, Z₃² or 3^{1+2}_+, and there is no element of order 27;
- the Sylow 7-subgroup has order ≤ 7, and the centraliser of an element of order 7 has no element of order 2 or 5.

This uses neither Kramer 1985, Cigić 1985 nor Gordon 1994.

**Further structure of Aut Π** (for every plane Π of order 20):

| result | note | method | confidence |
|---|---|---|---|
| **Order 7.** If Π has a collineation τ of order 7, then ⟨τ⟩ ⊴ Aut Π, Aut Π fixes the antiflag of τ, C(τ) is Z₇ or Z₂₁, and \|Aut Π\| divides 126. | [`order7.md`](notes/order7.md) | by hand + one computer result (H7 below); CFSG | 90% |
| **No simple subgroups.** Aut Π contains no non-abelian simple group (A₅, PSL(2,7), PSL(2,8) and those containing them). | [`nonsolvable.md`](notes/nonsolvable.md) | by hand; CFSG; no computer, no Kramer | 93% |
| **Non-solvable ⇒ SL(2,5).** If Aut Π is not solvable, it contains SL(2,5). | [`nonsolvable.md`](notes/nonsolvable.md) | by hand; CFSG; no computer, no Kramer | 90% |
| **H7.** No homology of order 19 commutes with a collineation of order 7. | [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md), [`code/z133/`](code/z133/) | computer, two independent programs | 97% |

None of these uses Kramer 1985; "CFSG" means the list of simple groups relies on the classification of finite simple groups.

> **Status.** **Not peer reviewed.** The dependencies and confidence of each result are in the tables above and in each note. Theorem S in [`notes/sylow.md`](notes/sylow.md) is by hand and uses only Ghinelli–Jungnickel, Hall's multiplier theorem and Baer's theorem on involutions; our confidence is 90% (per result in that note).
> Most derivations and all programs were made by AI (Claude, Anthropic) under the author's direction.

## Terms

- A **projective plane of order n** has n² + n + 1 points and as many lines. Every line has n + 1 points and every point is on n + 1 lines. Two points span one line, and two lines meet in one point. For n = 20 there are 421 points; whether such a plane exists is open.
- A **collineation** is a permutation of the points that maps lines to lines. Aut Π is the group of all of them.
- An **elation** (or **homology**) is a collineation that fixes every point of a line (the axis) and every line through a point (the centre), with the centre on the axis (or off the axis).

## Known results on order 20 (primes dividing |Aut Π|)

| prime | status |
|---|---|
| 421 | excluded: no cyclic difference set (Gordon 1994); also by hand from Hall's multiplier theorem (Proposition 3 of [`sylow.md`](notes/sylow.md)) |
| 23 and larger, 11, 13 | excluded: elementary (Lemma 1) |
| 17 | excluded: Cigić 1985; also by hand (Theorem 4 of [`sylow.md`](notes/sylow.md)) |
| 19, homology | excluded: Kramer 1985. Without it: Aut Π ≅ Z₁₉ ([`homology19_group.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19_group.md)) |
| 19, triangle type | Aut Π ≅ Z₁₉; see [projective-plane-order-20-collineation-19](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19) (D19, B, A1, A7 removed) |
| 7 | open; if present, ⟨τ⟩ ⊴ Aut Π and Aut Π is Z₇, D₁₄, Z₂₁ or F₂₁ ([`order7.md`](notes/order7.md), Theorem D′ in [`solvable.md`](notes/solvable.md), Theorem Z in [`z3xf21.md`](notes/z3xf21.md), Theorem F42 in [`f42.md`](notes/f42.md)) |
| 5 | open; Sylow 5-subgroup of order ≤ 5²; {2,5}-subgroups of order ≤ 100 ([`order400.md`](notes/order400.md), [`order200.md`](notes/order200.md)), and not of order 80 ([`order4.md`](notes/order4.md)); and not of order 100 ([`z10.md`](notes/z10.md), [`order100.md`](notes/order100.md), [`h100c.md`](notes/h100c.md)), nor 50 or 40 ([`order50.md`](notes/order50.md), [`order40.md`](notes/order40.md)), so of order ≤ 25; no element of order 25, and no subgroup of order 25 containing an elation ([`e25.md`](notes/e25.md)); an element of order 5 with 16 fixed points commutes with no involution, so Z₁₀ and Z₂ × Z₁₀ have a_τ ≠ 3, and if a_τ = 3 then Aut Π is Z₅ or Z₅² of type (3, 1) ([`n1.md`](notes/n1.md)) |
| 3 | open; Sylow 3-subgroup is 1, Z₃, Z₉, Z₃² or 3^{1+2}_+; no Z₃ × Z₂² ([`charparity.md`](notes/charparity.md)); no 2O ([`charparity2.md`](notes/charparity2.md)); no (Z₄ × Z₄) ⋊ Z₃ and no group of order 36, so {2,3}-subgroups have order ≤ 27 ([`order48.md`](notes/order48.md), [`order36.md`](notes/order36.md)) |
| 2 | open; Sylow 2-subgroup of order ≤ 2⁴ with at most 3 involutions; no D₈ ([`parity.md`](notes/parity.md)); of order 16 only Z₁₆, Q₁₆, Z₄ × Z₄, Z₄ ⋊ Z₄ ([`charparity2.md`](notes/charparity2.md)); no element of order 8 and no Q₈, so the Sylow 2-subgroup is 1, Z₂, Z₄, Z₂², Z₄ × Z₂, Z₄ × Z₄ or Z₄ ⋊ Z₄ ([`order4.md`](notes/order4.md)) |

Groups that are known not to occur:
- D₄₂, the Frobenius group ⟨ρ, α⟩ with ρ of order 21 and α an inverting involution (Janko–van Trung 1980, Theorem B; also Theorem D′ here);
- groups of order 19², 19²·2 and 19²·18 (Kramer 1985).

## Contents

- [`notes/sylow.md`](notes/sylow.md): Theorem S (Sylow subgroups of Aut Π for every plane of order 20, no collineation of order 17) with proofs by hand, the results used, controls and confidence.
- [`notes/order7.md`](notes/order7.md): Theorem 7 (Aut Π when there is a collineation of order 7), Lemma S3, no PSL(2,7), and the list of possible simple groups (CFSG).
- [`notes/nonsolvable.md`](notes/nonsolvable.md): no non-abelian simple subgroups; a non-solvable Aut Π contains SL(2,5).
- [`notes/sl25.md`](notes/sl25.md): no SL(2,5) (Theorem SL) and its general form SL′ (a mod p argument on orbit matrices), with computer checks and controls PG(2,5), (2,9), (2,11), (2,19), (2,29).
- [`notes/solvable.md`](notes/solvable.md): Aut Π is solvable (Theorem A), the orders that remain (Theorem B), Z₅² (Proposition 2) and its general form G3.
- [`notes/parity.md`](notes/parity.md): Lemma P (the orbit-matrix determinant; if a prime dividing n to an odd power does not divide |G|, the number of orbits is odd), Theorem 9 (no D₈ when n ≡ 4 mod 8 is not a square), corollaries for n = 20 and the {2,3}-groups.
- [`notes/order400.md`](notes/order400.md): Lemma 12.1 (if 25 divides the order of a {2,5}-group, its involutions are elations with the fixed centre and axis, and it is semiregular off the axis) and Theorem 12 (no subgroup of order 400), with the computation, an independent re-computation and controls.
- [`notes/charparity.md`](notes/charparity.md): Lemma Q\* (if a prime p divides n to an odd power and p ∤ |G|, an irreducible character of orthogonal type, or complex and p-adically self-conjugate, has even multiplicity in the point permutation character), Theorem 11 (no Z₃ × Z₂² for n = 20), corollaries ({2,3}-groups of order ≤ 48, the group of order 126), with controls.
- [`notes/order200.md`](notes/order200.md): Theorem 12.5 (no {2,5}-subgroup of order 200, so {2,5}-subgroups have order ≤ 100): the four equations for the two point orbits, the image in the Sylow 2-subgroup (only Z₄ × Z₂), the search over one line orbit, an independent re-computation, the history of the computation and controls.
- [`notes/charparity2.md`](notes/charparity2.md): Lemma Q2 (discriminant for characters of order 2), Proposition 14.1 (subgroups of order 16), Lemma Q3 (discriminant for orthogonal characters of higher degree), applications, Proposition 14.5 (conditions at the primes 2, 3, 7), Lemma 16.1 (point stabilisers in 2-groups), Theorem 16.2 (no 2O), Proposition 16.3 (order 80).
- [`notes/z3xf21.md`](notes/z3xf21.md): Theorem Z (no collineation group Z₃ × F₂₁ of order 63) and Corollary Z (the groups with an element of order 7): the array, the 32 classes of row 0, the search, the subplane of order 4 in the last class, the free design and transversal spreads, controls and confidence.
- [`notes/order4.md`](notes/order4.md): Lemma A (an involution commuting with an element of order 5 is an elation with its centre and axis), Lemma B (fixed points of an element of order 4 on the axis, n ≡ 4 mod 8), Theorem C (a collineation of order 4 fixes one point; no element of order 8, no Q₈, no SL(2, 3)), Theorem 80 (no {2, 5}-subgroup of order 80), Proposition 100a, and the groups of order 100 that remain.
- [`notes/z10.md`](notes/z10.md): Theorem Z10 (no collineation group Z₁₀ × Z₁₀): the quotient by the involutions, the 4 × 4 array over Z₅², the search, the independent re-computation and controls.
- [`notes/order100.md`](notes/order100.md): Proposition 100b (order 100, Sylow 2-subgroup Z₄, an elation subgroup): the model, the hand proof for Dic₅, the two searches for Z₂₀, controls.
- [`notes/order48.md`](notes/order48.md): Theorem 48 (no (Z₄ × Z₄) ⋊ Z₃, so {2,3}-groups have order ≤ 36): the quotient design, the 5 × 20 array over A₄, the two searches, the control PG(2, 16); Proposition 40a (order 40: a_τ ≠ 2).
- [`notes/order36.md`](notes/order36.md): Theorem 36 (no collineation group of order 36, so {2,3}-groups have order ≤ 27): the five groups, the quotient STD₂[20; 10], the three stages, the two searches, the control PG(2, 8).
- [`notes/h100c.md`](notes/h100c.md): Theorem H100c (no subgroup of order 100 with Sylow 2-subgroup Z₄): the 9 pairs (H, W), the half array, the two searches, controls; the bound |Aut Π| ≤ 50.
- [`notes/order50.md`](notes/order50.md): Theorem 50 (no subgroup of order 50): the five groups, Theorem E (elation subgroup), Lemma 31, model HQ for Z₅ × Z₁₀, the two searches, controls.
- [`notes/order40.md`](notes/order40.md): Theorem 40 (no subgroup of order 40): the four groups, Propositions 40b, 40c, 40d, the two searches, controls.
- [`notes/f42.md`](notes/f42.md): Theorem F42 (no F₄₂ = Z₇ ⋊ Z₆, so the order-7 case has order ≤ 21): the fixed structure, the pencil at the centre of t, the searches, the independent SAT and clique searches, controls PG(2, 8), PG(2, 32).
- [`notes/e25.md`](notes/e25.md): Theorem E25 (no subgroup of order 25 containing an elation, so no collineation of order 25): the free action of P/U (Lemma 1, with a proof for Z₅² by Bruck's bound), the quotient STD₅[20; 4] and the array over Z₅, the two searches, controls PG(2, 8), PG(2, 16).
- [`notes/n1.md`](notes/n1.md): Theorem N1 (an element of order 5 with a_τ = 3 commutes with no involution) by hand, its corollaries (Z₁₀ and Z₂ × Z₁₀ have a_τ ≠ 3; a_τ = 3 forces Aut Π ≅ Z₅ or Z₅² of type (3, 1); Lemma 31 again), controls PG(2, 16).
- [`code/sl25/`](code/sl25/): the orbit-matrix programs and inputs for SL(2,5), with expected output.
- [`code/z133/`](code/z133/): the two programs for H7 (Proposition H7 of [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md)), the plane checker, commands and expected output.
- [`code/order400/`](code/order400/): the programs and logs for Theorem 12, and (in `independent/`) the independent re-computation.
- [`code/order200/`](code/order200/): the programs and logs for Theorem 12.5, and (in `independent/`) the independent re-computation and the provenance check of the log.
- [`code/z3xf21/`](code/z3xf21/): the search `zpsi.c` with its logs and controls, and (in `subplane/`) the programs and outputs for the last class.
- [`code/order4/`](code/order4/): the control for Lemma B and the searches for Theorem 80 and Proposition 100a, and (in `independent/`) the independent re-computations.
- [`code/z10/`](code/z10/): the programs and logs for Theorem Z10, and (in `independent/`) the independent re-computation.
- [`code/order100/`](code/order100/): the programs and logs for Proposition 100b, and (in `independent/`) the independent re-computation.
- [`code/order48/`](code/order48/): the programs and logs for Theorem 48, and (in `independent/`) the independent re-computation.
- [`code/order36/`](code/order36/): the programs and logs for Theorem 36, and (in `independent/`) the independent re-computation.
- [`code/h100c/`](code/h100c/): the programs and logs for Theorem H100c, and (in `independent/`) the independent re-computation.
- [`code/order50/`](code/order50/), [`code/order40/`](code/order40/): the programs and logs for Theorems 50 and 40, and (in `independent/`) the independent re-computations.
- [`code/f42/`](code/f42/): the programs and logs for Theorem F42, and (in `independent/`) the independent re-computation.
- [`code/e25/`](code/e25/): the programs and logs for Theorem E25, and (in `independent/`) the independent re-computation.
- [`code/n1/`](code/n1/): the controls for Theorem N1 (PG(2, 16) and the last steps), and (in `independent/`) the independent control.
- [`code/charparity2/`](code/charparity2/): controls for Lemmas Q2 and Q3, and (in `independent/`) the re-checks (groups of order 16, the shapes of 2O and SL(2, 3), a second sample for Q3).

## References

- D. Ghinelli, D. Jungnickel, On finite projective planes in Lenz–Barlotti class at least I.3, Adv. Geom. (2003), Special Issue, S28–S48.
- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007).
- E. Kramer, Mat. Vesnik 37 (1985) 385–388 (zbMATH 0587.51007); Rad JAZU 413 (1985) 31–37 (zbMATH 0591.51005).
- Dž. Cigić, Rad (Sarajevo) 78 (1985) 45–51 (zbMATH 0576.51006).
- Z. Janko, Tran van Trung, On projective planes of order twelve and twenty, Math. Z. 173 (1980) 199–201.
- M. Hall Jr., Cyclic projective planes, Duke Math. J. 14 (1947) 1079–1090.
- R. H. Bruck, Difference sets in a finite group, Trans. Amer. Math. Soc. 78 (1955) 464–481.
- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
- R. Baer, Polarities in finite projective planes, Bull. Amer. Math. Soc. 52 (1946) 77–93.
- D. M. Gordon, The prime power conjecture is true for n < 2,000,000, Electron. J. Combin. 1 (1994) #R6.
- P. Dembowski, F. Piper, Quasiregular collineation groups of finite projective planes, Math. Z. 99 (1967) 53–75.

## License

Text: CC BY 4.0. Code: MIT. See [`LICENSE`](LICENSE) and [`code/LICENSE`](code/LICENSE).
