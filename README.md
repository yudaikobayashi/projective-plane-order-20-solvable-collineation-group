# The collineation group of a projective plane of order 20 is solvable

**Main result.** Let Π be a projective plane of order 20 (whether one exists is open). Then **Aut Π is solvable**, and:

- **if Π has no homology of order 19, then |Aut Π| ≤ 100, or Aut Π ≅ Z₁₉ ⋊ Z₉** (order 171; an element of order 19 fixing a triangle; this group is not excluded here);
- **if Π has a homology of order 19, then |Aut Π| ≤ 760.**

So |Aut Π| ≤ 760 for every plane of order 20. ([`notes/solvable.md`](notes/solvable.md), Theorems A and B.) Kramer 1985 states, by computer, that there is no homology of order 19; we do not use this, but if one accepts it, |Aut Π| ≤ 171 for every plane of order 20, and |Aut Π| ≤ 100 unless Aut Π ≅ Z₁₉ ⋊ Z₉.

More precisely, |Aut Π| divides 2⁴·3³·5²·7·19, 15 ∤ |Aut Π|, and one of the following holds:

| case | Aut Π |
|---|---|
| 7 divides the order | Z₇, D₁₄, Z₂₁, F₂₁, F₄₂ or Z₃ × F₂₁ (order ≤ 63); there is no D₄₂ and no group of order 126 |
| order 19, triangle type | order 19, 57 or 171 (171 only for Z₁₉ ⋊ Z₉; order 19 unless type B or A1 occurs) |
| order 19, homology | order divides 760 (if 5 divides it), or 684 or 456 (if not) |
| a {2,3}-group | order ≤ 48; order 48 only for (Z₄ × Z₄) ⋊ Z₃; there is no Z₃ × Z₂², no D₈ and no 2O |
| a {2,5}-group | order divides 400 and is not 400 or 200, so ≤ 100; the Sylow 5-subgroup is normal |

The results on collineations of order 19 (the normaliser of a collineation of order 19, no D19, a homology of order 19 is normal) are in [projective-plane-order-20-collineation-19](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19). They are linked below where they are used.

| ingredient | where | method | confidence |
|---|---|---|---|
| Sylow bounds: \|Aut Π\| divides 2⁴·3³·5²·7·19 | [`sylow.md`](notes/sylow.md) | by hand | 90% |
| no non-abelian simple subgroup; non-solvable ⇒ contains SL(2,5) | [`nonsolvable.md`](notes/nonsolvable.md) | by hand, CFSG | 93%, 90% |
| no SL(2,5) | [`sl25.md`](notes/sl25.md), [`code/sl25/`](code/sl25/) | by hand (computer check agrees) | 95% |
| Aut Π solvable | [`solvable.md`](notes/solvable.md) | the three rows above | 90% |
| order 7 ⇒ \|Aut Π\| divides 126 | [`order7.md`](notes/order7.md) | by hand + computer (H7) | 90% |
| homology of order 19 is normal; \|Aut Π\| divides 20520 | [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md) | by hand; the bound uses H7 | 90% |
| H7: no homology of order 19 commutes with an element of order 7 | [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md), [`code/z133/`](code/z133/) | computer, two independent programs | 97% |
| order 19 triangle type: no inverting involution (D19) | [`d19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/d19.md), [`code/d19/`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/tree/main/code/d19/) | Theorem D by hand + computer | 98% |
| no D₈ (all n ≡ 4 mod 8, non-square), via the parity of the number of orbits; at most 3 involutions in a 2-group | [`parity.md`](notes/parity.md) | by hand | 96% (n = 20) |
| parity of character multiplicities (Lemma Q\*); no Z₃ × Z₂²; {2,3}-groups of order ≤ 48; order 126 only for (Z₇ × Z₃) ⋊ Z₆ | [`charparity.md`](notes/charparity.md) | by hand (computer controls) | 95% (Q\*, Theorem 11), 93% (corollaries) |
| {2,3}-, {2,5}-groups, no element of order 15, the case distinction of Theorem B | [`solvable.md`](notes/solvable.md) | by hand (the bounds use the computer results below) | 88% (Theorem B as a whole) |
| no subgroup of order 400 (bound ≤ 400 → ≤ 200): if 25 divides \|H\| for a {2,5}-group H, all involutions are (c, l)-elations and H is semiregular off l; for \|H\| = 400 the (20, 20, 20, 1) relative difference set has a contradiction in every case (396 cases) | [`order400.md`](notes/order400.md), [`code/order400/`](code/order400/) | by hand + computer, two independent programs | 95% |
| no {2,5}-subgroup of order 200 (bound ≤ 200 → ≤ 100): the Sylow 2-subgroup must be Z₄ × Z₂, and one line orbit already has a contradiction in every case (28 group cases, 361 inputs) | [`order200.md`](notes/order200.md), [`code/order200/`](code/order200/) | by hand + computer, two independent programs | 95% |
| discriminant conditions on character components (Lemmas Q2, Q3; other primes); subgroups of order 16 are Z₁₆, Q₁₆, Z₄ × Z₄ or Z₄ ⋊ Z₄; point stabilisers in 2-groups with one centre have order ≤ 4 (Lemma 16.1); **no 2O**; shape of {2,5}-groups of order 80 | [`charparity2.md`](notes/charparity2.md), [`code/charparity2/`](code/charparity2/) | by hand (computer controls; groups of order 16 and the shapes of 2O re-checked by computer) | Q2 95%, Q3 93%, order 16 90%, Lemma 16.1 97%, no 2O 95%, other primes 90%, order 80 92% |
| no D₄₂, hence no group of order 126 (Theorem D′) | [`solvable.md`](notes/solvable.md) §8; proof in [projective-planes-dihedral-groups-hadamard-designs](https://github.com/yudaikobayashi/projective-planes-dihedral-groups-hadamard-designs) | by hand + computer, two independent programs | 94% |
| homology of order 19: \|Aut Π\| ≤ 760 (Corollary 6′: the {2,3}-part 72 of 1368 does not occur) | [`solvable.md`](notes/solvable.md) §6 | by hand, from Proposition 6 and Corollary 11.3 | as those |

**What the results rely on.** Published results: Ghinelli–Jungnickel 2003, Theorem 5.7(c) (read by us); Hall's first multiplier theorem (order 421); Baer's theorem on involutions; Bruck's bound m² ≤ n for subplanes; the classification of finite simple groups (CFSG: the list of simple groups whose order divides 2⁴·3³·5²·7·19), with standard facts on small groups (subgroups, Schur multipliers, the stability-group theorem). Computer results: H7 (only for the order-7 case and the bound 20520), the D19 search (only for the triangle-type case), the order-400 and order-200 searches (only for the bound 100 instead of 400 for {2,5}-groups) and the D₄₂ search of Theorem D′ (only for the bound 63 instead of 126 in the order-7 case). Kramer 1985, Cigić 1985 and Gordon 1994 are not used.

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
| 19, homology | excluded: Kramer 1985. Without it: ⟨ψ⟩ ⊴ Aut Π and \|Aut Π\| divides 20520; no element of order 7 commutes with ψ (computer) ([`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md)) |
| 19, triangle type | open; see [projective-plane-order-20-collineation-19](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19) (D19 and A7 removed; B, A1 remain). Sylow 19-subgroup has order ≤ 19 (without Kramer) |
| 7 | open; if present, ⟨τ⟩ ⊴ Aut Π and Aut Π is Z₇, D₁₄, Z₂₁, F₂₁, F₄₂ or Z₃ × F₂₁ ([`order7.md`](notes/order7.md), Theorem D′ in [`solvable.md`](notes/solvable.md)) |
| 5 | open; Sylow 5-subgroup of order ≤ 5²; {2,5}-subgroups of order ≤ 100 ([`order400.md`](notes/order400.md), [`order200.md`](notes/order200.md)) |
| 3 | open; Sylow 3-subgroup is 1, Z₃, Z₉, Z₃² or 3^{1+2}_+; no Z₃ × Z₂² ([`charparity.md`](notes/charparity.md)); no 2O ([`charparity2.md`](notes/charparity2.md)) |
| 2 | open; Sylow 2-subgroup of order ≤ 2⁴ with at most 3 involutions; no D₈ ([`parity.md`](notes/parity.md)); of order 16 only Z₁₆, Q₁₆, Z₄ × Z₄, Z₄ ⋊ Z₄ ([`charparity2.md`](notes/charparity2.md)) |

Groups that are known not to occur:
- the Frobenius group of order 42 (Janko–van Trung 1980);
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
- [`code/sl25/`](code/sl25/): the orbit-matrix programs and inputs for SL(2,5), with expected output.
- [`code/z133/`](code/z133/): the two programs for H7 (Proposition H7 of [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md)), the plane checker, commands and expected output.
- [`code/order400/`](code/order400/): the programs and logs for Theorem 12, and (in `independent/`) the independent re-computation.
- [`code/order200/`](code/order200/): the programs and logs for Theorem 12.5, and (in `independent/`) the independent re-computation and the provenance check of the log.
- [`code/charparity2/`](code/charparity2/): controls for Lemmas Q2 and Q3, and (in `independent/`) the re-checks (groups of order 16, the shapes of 2O and SL(2, 3), a second sample for Q3).

## References

- D. Ghinelli, D. Jungnickel, On finite projective planes in Lenz–Barlotti class at least I.3, Adv. Geom. (2003), Special Issue, S28–S48.
- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007).
- E. Kramer, Mat. Vesnik 37 (1985) 385–388 (zbMATH 0587.51007); Rad JAZU 413 (1985) 31–37 (zbMATH 0591.51005).
- Dž. Cigić, Rad (Sarajevo) 78 (1985) 45–51 (zbMATH 0576.51006).
- Z. Janko, Tran van Trung, On projective planes of order twelve and twenty, Math. Z. 173 (1980) 199–201.
- M. Hall Jr., Cyclic projective planes, Duke Math. J. 14 (1947) 1079–1090.
- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
- D. M. Gordon, The prime power conjecture is true for n < 2,000,000, Electron. J. Combin. 1 (1994) #R6.
- P. Dembowski, F. Piper, Quasiregular collineation groups of finite projective planes, Math. Z. 99 (1967) 53–75.

## License

Text: CC BY 4.0. Code: MIT. See [`LICENSE`](LICENSE) and [`code/LICENSE`](code/LICENSE).
