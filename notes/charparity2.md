# Discriminants of character components, subgroups of order 16, and no 2O

Π is a projective plane of order n (in §1 and §3 general; from §2 on mostly n = 20) and G a group of collineations. This note continues [`charparity.md`](charparity.md): Lemma Q\* there controls the **parity** of the multiplicity of a character in the point permutation character (the rank of a form); here we control its **discriminant** (Lemmas Q2 and Q3), and add a lemma on point stabilisers in 2-groups (Lemma 16.1). We use [`charparity.md`](charparity.md), [`parity.md`](parity.md), [`solvable.md`](solvable.md), [`order400.md`](order400.md) and [`sylow.md`](sylow.md). Notation as there: involutions of a plane of order 20 are elations; E(C, ℓ) is the group of elations with centre C and axis ℓ; for an orbit O, |O| is its length.

## Main results

**Lemma Q2.** Let p be an odd prime with v_p(n) odd, and G a group of collineations with p ∤ |G|. Let χ be a character of G of order 2, and r the number of point orbits whose stabiliser lies in ker χ. Then r is even and
  ∏ |O| · (−1)^{r/2} is a square mod p (product over these r orbits).
For the trivial character: the number r of all point orbits is odd and ∏ |O| · (−1)^{(r−1)/2} is a square mod p. The same holds for the line orbits.
For n = 20, p = 5 (−1 is a square; 2, 3, 7 are non-squares and 19 a square mod 5): **Σ (v₂ + v₃ + v₇)(|O|) is even**, the sum over the orbits whose stabiliser lies in ker χ.

**Proposition 14.1.** A subgroup of order 16 of Aut Π (n = 20) is isomorphic to Z₁₆, Q₁₆, Z₄ × Z₄ or Z₄ ⋊ Z₄. (Z₈ × Z₂, M₁₆ and Z₂ × Q₈ do not occur.)

**Lemma Q3.** Let p be an odd prime with v_p(n) odd, G a group of collineations with p ∤ |G|, and χ an irreducible character of G of orthogonal type with values in Q_p, realised on a Z_p-lattice W of rank d with a G-invariant unimodular symmetric form β. For a point orbit O with stabiliser H_O put m_O = dim W^{H_O} and δ_O = disc(β|W^{H_O}). Then r = Σ_O m_O is even (Lemma Q\*) and
  ∏_O (|O|/d)^{m_O} · δ_O ≡ (−1)^{r/2} · (square) (mod p).
The same holds for the lines.

**Proposition 14.5 (other primes).** Let n = 20, 5 ∤ |G|, and χ a rational-valued character of orthogonal type to which Lemma Q2 or Q3 applies (with the form h of §5 defined over Q). If the point and line orbits have the same lengths and stabilisers, then, with D = (−1)^{r/2} det h = ±2^a 3^b 7^c 19^e, **a, b and c are each even** (Lemmas Q2 and Q3 give only that a + b + c is even).

**Lemma 16.1.** Let S be a 2-group of collineations of a plane of order 20 whose involutions all have the same centre C. Then the stabiliser in S of a point R ≠ C has order at most 4. Dually, if all involutions have the same axis ℓ, the stabiliser of a line ≠ ℓ has order at most 4.

**Theorem 16.2.** A projective plane of order 20 has no collineation group isomorphic to 2O, the binary octahedral group of order 48.

**Corollaries.**
- 16.2a: a {2, 3}-subgroup of Aut Π has order ≤ 48, and order 48 only for (Z₄ × Z₄) ⋊ Z₃ (this sharpens Corollary 11.3 of [`charparity.md`](charparity.md), where 2O remained).
- 16.2b: the shapes of the remaining small groups on ℓ ∖ {C} (§6): for Z₄ × Z₄ and Z₄ ⋊ Z₄ five orbits of length 4; (Z₄ × Z₄) ⋊ Z₃ a single shape; SL(2, 3) a single shape (f₄ = 5); Z₃ ⋊ Z₄ (with ρ of Fano type) f₄ ∈ {1, 5}.
- **Proposition 16.3** (order 80): if H = ⟨τ⟩ ⋊ S ≤ Aut Π with τ of order 5 and |S| = 16, then τ is of flag type (a = 0) or an elation with the centre and axis of the involutions of S.

**Known and new.** As for Lemma Q\*: the tools (lattices of G-maps into the permutation lattices, and the incidence map) are in the spirit of Hughes (1957) and Lander (1983); Q2 and Q3 add the discriminant, via Springer's theorem on the Witt group of Q_p. We have not found Lemmas Q2, Q3, 16.1 or Theorem 16.2 in the literature, and do not claim the lemmas are new.

**Confidence** (our own estimates after an independent re-derivation and, where stated, re-computation; not peer reviewed):

| result | confidence | method |
|---|---|---|
| Lemma Q2 | 95% | by hand; computer controls |
| Proposition 14.1 | 90% | by hand (uses Theorem 14 of sylow.md and Lemma Q\*); group list re-checked by computer |
| Lemma Q3 | 93% | by hand; computer controls (2 independent samples) |
| applications (§4) | 92% | by hand; re-checked |
| Proposition 14.5 | 90% | by hand (Hilbert symbols checked by hand) |
| Lemma 16.1 | 97% | by hand |
| Theorem 16.2 | 95% | by hand (uses Lemmas 16.1, Q\*, Q2); all shapes re-enumerated by computer |
| Proposition 16.3 | 92% | by hand |

Programs: [`code/charparity2/`](../code/charparity2/) (controls) and [`code/charparity2/independent/`](../code/charparity2/independent/) (the re-checks).

## 1. Lemma Q2

Notation of §1 of [`charparity.md`](charparity.md): N : Z^ℒ → Z^𝒫 the incidence map, NNᵀ = nI + J, and for χ ≠ 1 the map M : Λ_𝒫 → Λ_ℒ, φ ↦ Nᵀ ∘ φ, with σ(M)ᵀ h_ℒ M = n h_𝒫 (step 4 there).

*Proof.* Let χ have order 2. It is rational, W = Z with g acting by χ(g), and β(x, y) = xy.
1. **The form.** For an orbit O with stabiliser H_O ≤ ker χ fix x_O ∈ O and put e_O = Σ_{y ∈ O} χ(g_y) y, where y = g_y x_O (well defined, as H_O ≤ ker χ). These e_O form a Z-basis of the χ-component of Z^𝒫 (orbits with H_O ⊄ ker χ contribute nothing), they are orthogonal, and ⟨e_O, e_O⟩ = |O|. So **h_𝒫 = diag(|O|)** over these r orbits, and likewise h_ℒ. Since p ∤ |G| and |O| divides |G|, both are unimodular over Z_p.
2. **The isometry.** M is defined over Q, and Mᵀ h_ℒ M = n h_𝒫 (the J-term vanishes since χ ≠ 1). Both sides are non-degenerate, so **h_ℒ ≅ n h_𝒫 over Q**, in particular over Q_p.
3. **Witt group.** By Springer's theorem, W(Q_p) ≅ W(F_p) ⊕ W(F_p) (first and second residue forms). Write n = p^{2k+1} u with u a p-adic unit; then n h_𝒫 ≅ p u h_𝒫. The unimodular form h_ℒ maps to (h̄_ℒ, 0), and p u h_𝒫 maps to (0, ū h̄_𝒫). Isometric forms have the same Witt class, so h̄_ℒ = 0 and ū h̄_𝒫 = 0, i.e. **h̄_𝒫 = 0 in W(F_p)**: h̄_𝒫 is hyperbolic. So r is even and its discriminant is (−1)^{r/2}, i.e. ∏|O| · (−1)^{r/2} is a square mod p.
4. **The trivial character.** Here J does not vanish. With D_𝒫 = diag(|O|) over all orbits and v = n² + n + 1 = Σ|O|, split D_𝒫 ≅ ⟨v⟩ ⊥ D′_𝒫 (the vector 1 and its orthogonal complement, as in §1 of [`parity.md`](parity.md)); then D_ℒ ≅ ⟨v⟩ ⊥ n D′_𝒫, and as in step 3, D̄′_𝒫 = 0. So r − 1 is even and disc D_𝒫 = v · (−1)^{(r−1)/2}; v ≡ 1 (mod p). ∎

*Remarks.*
- Only "v_p(n) odd" is used (an earlier draft assumed in addition that n/p is a square mod p; that is not needed, since ū h̄ = 0 if and only if h̄ = 0).
- For the trivial character the parity of r is Corollary P1 of [`parity.md`](parity.md), and the square condition is the p-part of the rational equivalence noted there.
- For a character of order 3 the form is Hermitian over an unramified extension, where units are norms; Q2 gives nothing beyond Lemma Q\*(b).
- Q8: if Q₈ ≤ Aut Π, the numbers f_x of fixed points of the three subgroups of order 4 and the number F₀ of fixed points of Q₈ satisfy f_x ≡ F₀ (mod 4). For cyclic 2-groups Q2 gives nothing beyond f₄ ≡ 1 (mod 4).

*Controls (computer, [`code/charparity2/ctl_q2.py`](../code/charparity2/ctl_q2.py)).* PG(2, p), p = 3, 5, 7, 11, 13, 812 subgroups with p ∤ |G| (orders 2 to 864): 1528 characters of order 2 and 1624 trivial characters, on points and on lines, all as the lemma states. Without the sign (−1)^{r/2} the condition fails 290 times (p = 3, 7, 11), so the control tests the exact form.

## 2. Subgroups of order 16 (Proposition 14.1)

*Proof.* Let S ≤ Aut Π, |S| = 16. By Theorem 14 of [`sylow.md`](sylow.md) (see also Lemma 12.1 and its Remark in [`order400.md`](order400.md)) all involutions of S are elations with the same centre C and axis ℓ, there are at most 3 of them, and S is semiregular on the 400 points off ℓ (a stabiliser there is a 2-group without involutions). So there are **25 regular orbits off ℓ**. The groups of order 16 with at most 3 involutions are Z₁₆, Z₈ × Z₂, Z₄ × Z₄, Z₄ ⋊ Z₄, M₁₆, Q₁₆ and Z₂ × Q₈. The stabiliser of every point of ℓ contains Ω(S), the subgroup generated by the involutions.

Let χ be a character of S of order 2. It is of orthogonal type and 5 ∤ 16, so by Lemma Q\*(a) the number r_χ of point orbits with stabiliser in ker χ is even. 25 of them are off ℓ, and {C} does not count (its stabiliser is S). So an odd number, in particular at least one, of the orbits on ℓ ∖ {C} has its stabiliser in ker χ; that stabiliser contains Ω(S), so **Ω(S) ≤ ker χ**. This holds for every χ of order 2, and the intersection of their kernels is Φ(S), so **Ω(S) ≤ Φ(S)**. This fails for Z₈ × Z₂ (Φ ≅ Z₄, Ω ≅ Z₂²), M₁₆ (the same) and Z₂ × Q₈ (Φ ≅ Z₂, Ω ≅ Z₂²), and holds for the other four. ∎

*Example.* Z₈ × Z₂ = ⟨a⟩ × ⟨b⟩, χ(a) = 1, χ(b) = −1: b fixes ℓ pointwise, so f(a²) = f(a²b), and Σ_g χ(g) fix(g) = 400, r_χ = 25, odd.

*The remaining four* (by Lemmas P, Q\* and Q2; refined in §6 by Lemma 16.1). For Z₄ × Z₄ and Z₄ ⋊ Z₄ the kernel of S on ℓ is Ω(S), S/Ω ≅ Z₂² acts faithfully on ℓ ∖ {C}, the number of orbits of length 2 with a given stabiliser is even, the number of orbits of length 4 is odd, and the number n₀ of fixed points of S on ℓ ∖ {C} is ≡ 0 (mod 4) (so S has 1 + n₀ ≡ 1 (mod 4) fixed points in all, C included). For Z₁₆ the number of orbits is odd and Σ log₂ |O| is even.

*Re-check (computer, [`independent/grp16.py`](../code/charparity2/independent/grp16.py)).* All 14 groups of order 16 built from their own multiplication tables; the 7 with at most 3 involutions; for each, every possible orbit structure (25 regular orbits off ℓ, C, orbits on ℓ ∖ {C} with stabilisers containing Ω(S)) with r_χ computed from character sums. Shapes with all r_χ even: Z₈ × Z₂ 0 of 36, M₁₆ 0 of 36, Z₂ × Q₈ 0 of 161; Z₁₆, Q₁₆, Z₄ × Z₄, Z₄ ⋊ Z₄ have such shapes. The four groups agree with Proposition 14.1.

## 3. Lemma Q3

*Proof.*
1. **Multiplicity spaces.** For H ≤ G, Hom_G(W, Z_p[G/H]) ≅ W^H via w ↦ φ_w, φ_w(v) = Σ_{gH} β(v, g w)[gH]. (Frobenius reciprocity holds over Z_p for the permutation module; Hom_H(W, Z_p) ≅ W^H because β is unimodular. Since p ∤ |H|, the projection (1/|H|) Σ_{h ∈ H} h is defined over Z_p and self-adjoint for β, so W^H is a direct summand and β|W^H is unimodular.)
2. **Schur's relations.** Σ_{g ∈ G} β(v, g w) β(v′, g w′) = (|G|/d) β(v, v′) β(w, w′) (W is absolutely irreducible since p ∤ |G|). Summing over cosets, the form on the multiplicity space of an orbit O is h(φ_w, φ_{w′}) = (|O|/d) β(w, w′), in the normalisation of step 3 of the proof of Lemma Q\*. Different orbits are orthogonal, so
   h_𝒫 ≅ ⊥_O (|O|/d) · β|W^{H_O},
   a unimodular form over Z_p (d divides |G|).
3. **Witt group.** As in §1, h_ℒ ≅ n h_𝒫 over Q_p, so h̄_𝒫 = 0 in W(F_p): the rank r is even and the discriminant is (−1)^{r/2}. Rescaling β by a unit u changes the discriminant by u^r, a square. ∎

For n = 20, p = 5, −1 and d^r are squares, so the condition reads: **∏_O |O|^{m_O} δ_O is a square mod 5.**

*Examples.*
1. A 2-dimensional character through S₃ (W the A₂ lattice): an orbit whose stabiliser maps to 1 in S₃ has m = 2, δ = 3; to a subgroup of order 2, m = 1, δ = 6; otherwise m = 0. With N₁, N₂ the numbers of such orbits: **N₂ is even, and 3^{N₁+N₂} ∏_{image of order 2} |O| ≡ (−1)^{r/2} · (square) (mod p)**. For n = 20: N₁ + Σ_{image of order 2} (v₂ + v₃ + v₇)(|O|) is even.
2. A 3-dimensional character through S₄ or A₄ (W the sum-zero part of Z⁴): image 1: m = 3, δ = 4; image Z₃: m = 1, δ = 12; image of order 2 inside V: m = 1, δ = 4; images V, A₄, S₄: m = 0.
3. A 6-dimensional character through F₄₂ (W the sum-zero part of Z⁷): for the image H̄ with orbit lengths s_j on the 7 points, m = (number of orbits) − 1 and δ = 7 ∏ s_j.

*Remarks.*
- Only "v_p(n) odd" is used (not p ∥ n).
- For an orthogonal character whose values are not in Q_p the same argument works in the residue field of Q_p(χ); if its degree over F_p is even, every element of F_p is a square there and the condition is empty. Not used below.
- For a complex character (Hermitian form over an unramified extension) the unimodular form is determined by its rank, so nothing beyond Lemma Q\*(b) follows. So **at p = 5, the 5-adic invariants of the forms (rank parity and discriminant) are exhausted by Lemmas P, Q\*, Q2 and Q3.** Other primes are §5.

*Controls (computer).* [`ctl_q3.py`](../code/charparity2/ctl_q3.py): example 1 on 1030 monomial subgroups of PG(2, p), p = 5, 7, 11, 13, 17 (orders 6 to 1536), points and lines, 2060 checks, no exception; without the sign 834 failures, without 3^{N₁} 48 failures. [`independent/ctl_q3f.py`](../code/charparity2/independent/ctl_q3f.py), a different sample (a homomorphism to the rotation group of the cube): 616 checks of 3-dimensional and 102 of 2-dimensional characters, no exception; without the sign 112 failures, without δ_O 160.

## 4. Applications to the remaining groups

- **Z₃ ⋊ Z₄** (ρ of order 3 of Fano type inverted by s of order 4; z = s² is an elation with centre C and axis ℓ). Fix(s) ⊆ Fix(z) = ℓ. Off ℓ, stabilisers have odd order: one orbit of length 4 (stabiliser ⟨ρ⟩; ρ fixes 4 points off ℓ and |N(⟨ρ⟩) : ⟨ρ⟩| = 4) and 33 regular orbits. On ℓ ∖ {C} the group acts through G/⟨z⟩ ≅ S₃; let n₁, n₂, n₃, n₆ be the numbers of orbits of lengths 1, 2, 3, 6. ρ fixes 2 points of ℓ ∖ {C}: n₁ + 2n₂ = 2; and n₁ + 2n₂ + 3n₃ + 6n₆ = 20. For χ of order 2 with kernel ⟨ρ, z⟩ ≅ Z₆, Lemma Q\* gives n₂ + n₆ even (33 + 1 + n₂ + n₆ orbits) and Lemma Q2 gives n₂ odd (33 · 3 + 2 + n₂ + 2n₆ even). So n₂ = 1, n₁ = 0, n₆ is odd, **(n₃, n₆) = (4, 1) or (0, 3), and f₄ = 1 + n₃ ∈ {5, 1}**; G fixes no point of ℓ other than C. (Lemma Q3 for the 2-dimensional character of S₃ agrees.)
- **(Z₄ × Z₄) ⋊ Z₃.** The Z₃ acts without fixed points on Z₄ × Z₄, the elements of order 3 are of Fano type with 3 fixed points on ℓ (they fix the flag (C, ℓ)), and off ℓ there are 4 orbits of length 16 (stabiliser Z₃) and 7 regular orbits. With Lemmas P, Q\*, Q2 and Q3 alone, four shapes on ℓ ∖ {C} remain; Lemma 16.1 leaves one (§6).
- **S₃** (ρ of antiflag type): the conditions hold automatically.
- **The group (Z₇ × Z₃) ⋊ Z₆ of order 126**: its orbits of each kind come in pairs, so the one-sided conditions Q2 and Q3 hold for all its orthogonal characters. (It is excluded by Theorem D′, see [`solvable.md`](solvable.md).)

So, apart from Proposition 14.1, Lemmas Q2 and Q3 remove no further group; they restrict the shapes.

## 5. Other primes (Proposition 14.5)

For a rational-valued χ, M is defined over Q, so h_ℒ ≅ n h_𝒫 is an **isometry over Q**, and gives conditions at every prime, not only at 5. Suppose the point and line orbits have the same lengths and stabilisers, so h_ℒ ≅ h_𝒫 =: h, of even rank r.

*Proof.* By Hasse–Minkowski, h ≅ 20h ≅ 5h if and only if the Hasse invariants agree at every place. For even r, s(c h)/s(h) = (c, det h)(c, −1)^{r(r−1)/2} = (c, D) with D = (−1)^{r/2} det h; at the real place c = 5 > 0 gives nothing. The orbit lengths divide |G|, whose prime divisors are among 2, 3, 7, 19 (5 ∤ |G|), so D = ±2^a 3^b 7^c 19^e. The Hilbert symbols: (5, 2)₂ = (5, 3)₃ = (5, 7)₇ = −1; (5, −1)_q = 1 for all q; (5, 3)₂ = (5, 7)₂ = (5, 2)₃ = 1; (5, 19)₁₉ = (5/19) = 1. So (5, D)₂ = (−1)^a, (5, D)₃ = (−1)^b, (5, D)₇ = (−1)^c, and (5, D)₅ = (−1)^{a+b+c} (the product formula). The condition is **a, b, c all even**; Lemmas Q2 and Q3 (at 5) give only a + b + c even. ∎

*Remarks.*
- For complex characters (Hermitian forms over K/K⁺), with the same shapes and r even, 20^r = N(20^{r/2}) is a norm and there is no condition. The non-trivial characters of F₂₁, Z₂₁ and Z₃ × F₂₁ are all complex, so the groups of odd order with an element of order 7 are not removed this way.
- Not checked: real characters whose values are not in Q (for example the 2-dimensional characters of D₁₄, with values in Q(ζ₇ + ζ₇⁻¹)); there the computation must be redone over Q(χ).
- *Control* ([`independent/ctl_q3f.py`](../code/charparity2/independent/ctl_q3f.py)): for real linear characters of monomial subgroups of PG(2, p) the isometry h_ℒ ≅ p h_𝒫 was checked at every place, 870 cases, no exception; a fictitious shape [1, 24, 4, 4, 4] + 8 × 48 that passes Lemma P and Lemma Q2 gives a contradiction at the prime 2. The candidate shapes of the remaining {2, 3}-groups give no contradiction.

## 6. Lemma 16.1 and its corollaries

*Proof of Lemma 16.1.* Every conjugate s ι s⁻¹ of an involution ι has centre s(C), so S fixes C, and S_R fixes C, R and the line CR. Suppose g ∈ S_R, g ≠ 1, fixes a line m′ ≠ CR through R. A power ι of g is an involution (S is a 2-group); it fixes C, R and m′. ι is an elation (n = 20 is even and not a square): its fixed points C, R lie on its axis, so the axis is CR; its fixed line m′ passes through its centre, so the centre is m′ ∩ CR = R ≠ C, against the hypothesis. So S_R is semiregular on the 20 lines ≠ CR through R, and |S_R| divides 20: |S_R| ≤ 4. The dual statement is proved dually. ∎

It applies to every subgroup of order 16 (all involutions in E(C, ℓ), §2) and to every 2-group with a single involution (cyclic and generalised quaternion groups).

**Corollaries (n = 20).** In each case R ∈ ℓ ∖ {C}, and the stabiliser of R contains all involutions.
- **Z₄ × Z₄, Z₄ ⋊ Z₄**: the stabiliser of R contains Ω(S) (order 4), so it is Ω(S): **ℓ ∖ {C} consists of 5 orbits of length 4**, and an element of order 4 fixes only C on ℓ (f₄ = 1).
- **Z₁₆**: orbit lengths (4, 8, 8) or (4, 4, 4, 4, 4) on ℓ ∖ {C}. **Q₁₆**: orbit lengths 4 and 8 only.
- **(Z₄ × Z₄) ⋊ Z₃**: the Sylow 2-subgroup S ≅ Z₄ × Z₄ is normal, and the 2-part of the stabiliser of R is exactly Ω(S); so its image in G/Ω(S) ≅ A₄ has order 1 or 3. An element of order 3 fixes 2 points of ℓ ∖ {C}. So ℓ ∖ {C} consists of **two orbits of length 4 (stabiliser Ω(S) ⋊ Z₃) and one of length 12 (stabiliser Ω(S))**, a single shape, with f₄ = 1. It passes Lemmas P, Q\*, Q2, Q3 and the conditions of §5.
- **SL(2, 3)** (z the central involution, with centre C and axis ℓ): a single shape: on ℓ ∖ {C} two orbits of length 4 (stabiliser Z₆) and two of length 6 (stabiliser Z₄), f₄ = 5; off ℓ two orbits of length 8 and 16 regular orbits. It passes Lemmas P, Q\*, Q3 and §5. (Re-check: [`independent/review_h_sl23.py`](../code/charparity2/independent/review_h_sl23.py): without Lemma 16.1, five shapes pass Q\* and Q2; with it, only this one.)

## 7. No 2O (Theorem 16.2)

*Proof.* Let G ≅ 2O ≤ Aut Π. Its Sylow 2-subgroup is Q₁₆, and its only involution z is central; z is an elation with centre C and axis ℓ, so G fixes C and ℓ, and G acts on ℓ ∖ {C} (20 points) through G/⟨z⟩ ≅ S₄.
1. **Off ℓ.** Stabilisers do not contain z (z fixes only the points of ℓ), so they have odd order: 1 or Z₃. An element ρ of order 3 commutes with z, so it is of Fano type (L1 of [`solvable.md`](solvable.md)); ℓ is a line of its Fano subplane, so ρ fixes 3 points of ℓ (C included) and 4 points off ℓ. In 2O, |N(⟨ρ⟩) : ⟨ρ⟩| = 4, so the 4 points form **one orbit of length 16**, and the remaining 384 points form **8 regular orbits**.
2. **On ℓ ∖ {C}.** The stabiliser G_R contains z, and its Sylow 2-subgroup lies in a conjugate of Q₁₆, whose involutions all have centre C. By Lemma 16.1 it has order ≤ 4, so the image of G_R in S₄ has 2-part ≤ 2. The image is not 1 (an orbit of length 24 > 20). So the image is: a subgroup of order 2 of the normal Klein group (type 2a, G_R ≅ Z₄ ≤ Q₈ ≤ SL(2, 3), orbit length 12), a transposition (type 2b, G_R ≅ Z₄ ⊄ SL(2, 3), length 12), Z₃ (G_R ≅ Z₆ ≤ SL(2, 3), length 8) or S₃ (G_R of order 12, not in SL(2, 3), length 4). Let n_{2a}, n_{2b}, n_{Z3}, n_{S3} be the numbers of such orbits.
3. **Lemma Q\*.** Let χ be the sign character of 2O (kernel SL(2, 3)); it is linear of order 2, hence of orthogonal type, and 5 ∤ 48. The point orbits whose stabiliser lies in SL(2, 3) are the 8 regular ones, the orbit of length 16, and the n_{2a} + n_{Z3} orbits of types 2a and Z₃ on ℓ (C does not count). So **9 + n_{2a} + n_{Z3} is even**.
4. **Lemma Q2.** For the same orbits, (v₂ + v₃)(|O|) is 5 for length 48, 4 for 16, 3 for 12 and 3 for 8, so 8 · 5 + 4 + 3 n_{2a} + 3 n_{Z3} is even: **n_{2a} + n_{Z3} is even**.

Steps 3 and 4 contradict each other. ∎

*Remarks.*
- The proof uses neither the length equation on ℓ nor the fixed points of ρ on ℓ. With them there are 4 possible shapes, each contradicting Q\* or Q2 or both.
- Without Lemma 16.1 (only Lemmas Q\*, Q2 and fix(ρ) = 2 on ℓ ∖ {C}) **two** shapes survive: orbits of lengths 12, 6, 2 on ℓ ∖ {C}, and two fixed points of G with three orbits of length 6 (stabilisers Z₈, Q₈, Q₈). Both contradict Lemma 16.1 (an earlier draft of ours found only the first and listed 2O as a remaining candidate).
- *Re-check (computer, [`independent/review_h_2o.py`](../code/charparity2/independent/review_h_2o.py)).* 2O as the 48 unit Hurwitz quaternions; its 8 irreducible characters and Frobenius–Schur indicators; all 475 G-sets of size 20 on ℓ ∖ {C} with stabilisers containing z, completed by the orbits off ℓ and C; Lemmas Q\* and Q2 for all orthogonal and 5-adically self-conjugate characters. With Lemma 16.1 no shape survives; without it the two shapes above. Controls: 2O ≤ SL(2, p) in PG(2, p), p = 7, 17, 23, and SL(2, 3) in PG(2, p), p = 5, 7, 11, 13 give no contradiction (there z is a homology, so these control the implementation, not the hypotheses of Lemma 16.1).

**Corollary 16.2a.** By Corollary 11.3 of [`charparity.md`](charparity.md), a {2, 3}-subgroup of order > 36 is 2O or (Z₄ × Z₄) ⋊ Z₃; so **order 48 occurs only for (Z₄ × Z₄) ⋊ Z₃**, with the single shape of §6. (Theorem 48 of [`order48.md`](order48.md) has since removed (Z₄ × Z₄) ⋊ Z₃, so {2, 3}-subgroups have order ≤ 36. Theorem 36 of [`order36.md`](order36.md) removes order 36: ≤ 27.)

## 8. {2, 5}-groups of order 80 (Proposition 16.3)

Let H = P ⋊ S ≤ Aut Π with |P| = 5, P = ⟨τ⟩, |S| = 16.
- **P is normal.** This is Theorem 4 of [`solvable.md`](solvable.md). Directly: otherwise there are 16 Sylow 5-subgroups, the Sylow 2-subgroup is normal, and τ acts on it non-trivially; a group of order 16 has an automorphism of order 5 only if it is Z₂⁴, which is excluded by Proposition 14.1.
- **(C, ℓ) = (c_τ, l_τ)**, where C, ℓ are the common centre and axis of the involutions of S (§2). If an involution inverts τ, this is Lemma 4.1 of [`solvable.md`](solvable.md). Otherwise all involutions of S centralise τ, so τ fixes C and ℓ; then C ∈ l_τ and c_τ ∈ ℓ, so C = c_τ or ℓ = l_τ. If C = c_τ and ℓ ≠ l_τ, then H fixes the line l_τ through C (P is normal; for a_τ ≥ 1, l_τ is the only line with two fixed points of τ, and for a_τ = 0 it is the only fixed line), and an involution, an elation with centre C and axis ℓ ≠ l_τ, fixes no point of l_τ ∖ {C}; so S is semiregular on the 20 points of l_τ ∖ {C}, and 16 | 20, a contradiction. The case ℓ = l_τ, C ≠ c_τ is dual (S semiregular on the 20 lines ≠ ℓ through c_τ).
- **Orbits.** H is semiregular off ℓ (a stabiliser meets P trivially, so it is a 2-group, and it contains no involution): 5 regular orbits. For R ∈ ℓ ∖ {C}, all involutions of H have centre C (they are conjugate into S, and H fixes C), so by Lemma 16.1 the Sylow 2-subgroup of H_R has order ≤ 4: |H_R| ∈ {1, 2, 4, 5, 10, 20}, and the orbit lengths on ℓ ∖ {C} (at most 20) are 20, 16, 8 or 4.
- **τ.** P is the only subgroup of order 5, so an orbit of length 16, 8 or 4 (stabiliser of order divisible by 5) is fixed pointwise by τ, and an orbit of length 20 (stabiliser of order 4) contains no fixed point of τ (the set of fixed points of τ is H-invariant). τ fixes 5a_τ points of ℓ ∖ {C}, so 5a_τ ∈ {0, 20}:

**τ is of flag type (a_τ = 0, and ℓ ∖ {C} is a single orbit of length 20) or a (C, ℓ)-elation (a_τ = 4).** The same holds dually. If a_τ = 4 and S is Z₄ × Z₄ or Z₄ ⋊ Z₄, then E(C, ℓ) contains ⟨τ⟩Ω(S) of order 20 and is semiregular on the 20 points ≠ C of a line through C, so |E(C, ℓ)| = 20 and Π is (C, ℓ)-transitive. (Later, [`order4.md`](order4.md) removes both cases: Theorem 80, no {2, 5}-subgroup of order 80. It also removes Z₁₆ and Q₁₆: Theorem C, no element of order 8 and no Q₈.)

## References

- D. R. Hughes, Collineations and generalized incidence matrices, Trans. Amer. Math. Soc. 86 (1957) 284–296.
- E. S. Lander, Symmetric Designs: An Algebraic Approach, Cambridge University Press, 1983.
- T. A. Springer, Quadratic forms over fields with a discrete valuation I, Indag. Math. 17 (1955) 352–362.
- T. Y. Lam, Introduction to Quadratic Forms over Fields, Graduate Studies in Mathematics 67, AMS, 2005 (Chapter VI).
- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
