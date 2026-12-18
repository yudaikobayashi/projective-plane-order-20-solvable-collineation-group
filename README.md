# The collineation group of a projective plane of order 20 is solvable

**Main result.** Let Π be a projective plane of order 20 (whether one exists is open). Then **Aut Π is solvable**, and **|Aut Π| ≤ 200**, unless Π has a homology of order 19, in which case |Aut Π| ≤ 1368. ([`notes/solvable.md`](notes/solvable.md), Theorems A and B; [`notes/order400.md`](notes/order400.md), Theorem 12.) Kramer 1985 states, by computer, that there is no homology of order 19; we do not use this, but if one accepts it, |Aut Π| ≤ 200 for every plane of order 20.

More precisely, |Aut Π| divides 2⁴·3³·5²·7·19, 15 ∤ |Aut Π|, and |Aut Π| divides 126 (if 7 divides it; order 126 only for (Z₇ × Z₃) ⋊ Z₆), 171 (order 19, triangle type), 760 or 1368 (order 19, homology), at most 48 ({2,3}-group: order ≤ 36, or 2O or (Z₄ × Z₄) ⋊ Z₃ of order 48; there is no Z₃ × Z₂²), or 400 but is not 400 ({2,5}-group, normal Sylow 5-subgroup; **there is no subgroup of order 400**, so the order is ≤ 200).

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
| {2,3}-, {2,5}-groups, no element of order 15, bound ≤ 400 / 1368 | [`solvable.md`](notes/solvable.md) | by hand | 88% (Theorem B as a whole) |
| no subgroup of order 400 (bound ≤ 400 → ≤ 200): if 25 divides \|H\| for a {2,5}-group H, all involutions are (c, l)-elations and H is semiregular off l; for \|H\| = 400 the (20, 20, 20, 1) relative difference set has a contradiction in every case (396 cases) | [`order400.md`](notes/order400.md), [`code/order400/`](code/order400/) | by hand + computer, two independent programs | 95% |

**What the results rely on.** Published results: Ghinelli–Jungnickel 2003, Theorem 5.7(c) (read by us); Hall's first multiplier theorem (order 421); Baer's theorem on involutions; Bruck's bound m² ≤ n for subplanes; the classification of finite simple groups (CFSG: the list of simple groups whose order divides 2⁴·3³·5²·7·19), with standard facts on small groups (subgroups, Schur multipliers, the stability-group theorem). Computer results: H7 (only for the order-7 case and the bound 20520), the D19 search (only for the triangle-type case) and the order-400 search (only for the bound 200 instead of 400). Kramer 1985, Cigić 1985 and Gordon 1994 are not used.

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
| 7 | open; if present, ⟨τ⟩ ⊴ Aut Π and \|Aut Π\| divides 126 ([`order7.md`](notes/order7.md)) |
| 5 | open; Sylow 5-subgroup of order ≤ 5²; no subgroup of order 400 ([`order400.md`](notes/order400.md)) |
| 3 | open; Sylow 3-subgroup is 1, Z₃, Z₉, Z₃² or 3^{1+2}_+; no Z₃ × Z₂² ([`charparity.md`](notes/charparity.md)) |
| 2 | open; Sylow 2-subgroup of order ≤ 2⁴ with at most 3 involutions; no D₈ ([`parity.md`](notes/parity.md)) |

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
- [`code/sl25/`](code/sl25/): the orbit-matrix programs and inputs for SL(2,5), with expected output.
- [`code/z133/`](code/z133/): the two programs for H7 (Proposition H7 of [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md)), the plane checker, commands and expected output.
- [`code/order400/`](code/order400/): the programs and logs for Theorem 12, and (in `independent/`) the independent re-computation.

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
