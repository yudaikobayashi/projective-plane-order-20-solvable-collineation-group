# Parity of character multiplicities, and no Z₃ × Z₂²

Π is a projective plane of order n (from §2 on, n = 20) and G a group of collineations. This note refines Lemma P of [`parity.md`](parity.md): instead of the number of orbits (the multiplicity of the trivial character), it controls the multiplicity of each non-trivial irreducible character. We use [`parity.md`](parity.md), [`solvable.md`](solvable.md), [`order7.md`](order7.md) and [`sylow.md`](sylow.md).

## Main results

**Lemma Q\*.** Let p be a prime with v_p(n) odd, and G a group of collineations of Π with p ∤ |G|. Let χ ≠ 1 be an irreducible character of G, and r_χ = (1/|G|) Σ_g χ(g) fix(g) its multiplicity in the point permutation character. Suppose that

- (a) χ is of orthogonal type (Frobenius–Schur indicator +1), or
- (b) χ is not real-valued, and some σ ∈ Gal(K/Q_p), K = Q_p(χ), satisfies σ ∘ χ = χ̄.

Then **r_χ is even.**

For a linear character of order d, (b) says: p^j ≡ −1 (mod d) for some j. For n = 20, p = 5: d = 2, 3, 6, 7, 9, 14, 18, 21 are covered; d = 4, 8, 12 are not (5 ≡ 1 mod 4), nor is d = 19 (5 has odd order 9 mod 19).

**Theorem 11.** A projective plane of order 20 has no collineation group isomorphic to Z₃ × Z₂².

**Corollaries (n = 20).**
- 11.1: for an element ρ of order 3 of Fano type, the Sylow 2-subgroups of C(ρ) are cyclic (1, Z₂ or Z₄).
- 11.2: Aut Π has no subgroup (Z₃² × Z₂²) ⋊ Z₃ (order 108), Z₃ × A₄, Z₂² ⋊ Z₉, Z₉ × Z₂² or Z₃² × Z₂².
- 11.3: a {2, 3}-subgroup of Aut Π has order ≤ 48, and order > 36 only if it is 2O (binary octahedral) or (Z₄ × Z₄) ⋊ Z₃ (both of order 48). (Later: 2O does not occur, Theorem 16.2 of [`charparity2.md`](charparity2.md); so order 48 only for (Z₄ × Z₄) ⋊ Z₃.)
- 11.4: if 7 divides |Aut Π| (so |Aut Π| divides 126), then |Aut Π| = 126 only for **(Z₇ × Z₃) ⋊ Z₆**, where a generator of Z₆ acts with order 6 on Z₇ and inverts Z₃. (This one does not use Lemma Q\*.) (Later: this group contains D₄₂ and does not occur, Theorem D′ in §8 of [`solvable.md`](solvable.md); so if 7 divides |Aut Π|, then |Aut Π| ≤ 63; with Theorem Z of [`z3xf21.md`](z3xf21.md), ≤ 42 (an earlier version added "≤ 21 with Janko–van Trung 1980"; that was a misreading, their group of order 42 is D₄₂).)

**Relation to the literature.** The tool, the lattice of G-maps from an irreducible lattice into the permutation lattices of points and lines, and the determinant of the incidence map on it, is in the spirit of Hughes (1957) and Lander (1983, orbit matrices); for the trivial character it is Lemma P. For a group of odd prime order Lemma Q\* is known: it is a theorem of Lander (1981; we have read only the abstract) that an automorphism of odd prime order q of a symmetric design fixes an odd number of points if a prime dividing the squarefree part of k − λ has even order modulo q; see also Lander 1983, Theorem 3.20(2) (read). We did not find the general form of Lemma Q\* (split by Frobenius–Schur type and p-adic self-conjugacy) in the literature we searched.

**Confidence** (our own estimates after an independent re-derivation; not peer reviewed): Lemma Q\* 95%; Theorem 11 95%; Corollaries 11.1–11.4 93%. By hand; the computations in §1 are controls only.

## 1. Lemma Q\*

Notation: 𝒫, ℒ the point and line sets; N : O^ℒ → O^𝒫 the incidence map, (Nf)(P) = Σ_{L ∋ P} f(L). N is G-equivariant, Nᵀ is its adjoint for the standard forms, and NNᵀ = nI + J.

*Setting.* K = Q_p(χ) is unramified over Q_p (the values of χ lie in Q(ζ_{|G|}) and p ∤ |G|); O is its ring of integers, with uniformiser p and valuation v extending v_p. Since p ∤ |G|:
- χ is realised over K (the p-adic Schur index is 1), by a G-stable O-lattice W of rank χ(1);
- W̄ = W/pW is absolutely irreducible;
- the central idempotent e_χ = (χ(1)/|G|) Σ_g χ(g⁻¹) g has coefficients in O, and O[G]e_χ ≅ End_O(W). By this Morita equivalence, for every O[G]-lattice X, the map w ⊗ φ ↦ φ(w) is an isomorphism W ⊗_O Hom_G(W, X) ≅ e_χX.

Put Λ_𝒫 = Hom_G(W, O^𝒫) and Λ_ℒ = Hom_G(W, O^ℒ). These are free of rank r_χ: since NNᵀ = nI + J is invertible over Q, N is a G-isomorphism over Q, so the point and line permutation characters are equal.

*Proof.* In case (a) let σ = 1; in case (b) σ ≠ 1 (χ is not real), and σ² = 1 on K since σ²∘χ = χ.

1. **Invariant form on W.** The σ-twist of W has character σ∘χ = χ̄, the character of the dual. So W_K carries a non-degenerate G-invariant form β, K-linear in the first and σ-semilinear in the second argument, unique up to a scalar (W_K is absolutely irreducible). In case (a) β is symmetric (indicator +1); in case (b) it can be taken σ-Hermitian. Scale β so that it is O-valued on W and not ≡ 0 mod p. Its reduction is a non-zero G-invariant form on W̄; its radical is a proper submodule, hence 0. So **β is unimodular** (det β ∈ O^×).
2. **e_χ is self-adjoint.** Use on O^𝒫 the form ⟨x, y⟩ = Σ x_P σ(y_P), which is unimodular, and for which g* = g⁻¹. Then e_χ* = (χ(1)/|G|) Σ_g σ(χ(g⁻¹)) g⁻¹ = (χ(1)/|G|) Σ_g χ(g) g⁻¹ = e_χ, since σ(χ(g⁻¹)) = χ̄(g⁻¹) = χ(g). So O^𝒫 = e_χO^𝒫 ⊥ (1 − e_χ)O^𝒫, and both summands are unimodular (the Gram determinant is the product of the two, a unit, and both factors lie in O). This is where hypothesis (a) or (b) is used; without it e_χ* is the idempotent of another character and e_χO^𝒫 is totally isotropic, giving no condition.
3. **The form on Λ_𝒫.** For φ, φ′ ∈ Λ_𝒫, the form (w, w′) ↦ ⟨φ(w), φ′(w′)⟩ on W is G-invariant, so it equals h_𝒫(φ, φ′) β(w, w′) for a scalar h_𝒫(φ, φ′) ∈ K. Under W ⊗ Λ_𝒫 ≅ e_χO^𝒫 the form is β ⊗ h_𝒫, and det(β ⊗ h_𝒫) = (det β)^{r} (det h_𝒫)^{χ(1)} with r = r_χ. The left side is a unit (step 2), and so is det β (step 1). So **v(det h_𝒫) = 0**. The same holds for h_ℒ on Λ_ℒ.
4. **The incidence map.** Let M : Λ_𝒫 → Λ_ℒ, φ ↦ Nᵀ ∘ φ. For x = φ(w), x′ = φ′(w′) in e_χO^𝒫: J x′ = ⟨x′, 1⟩ · 1 = 0, as 1 lies in the trivial component and χ ≠ 1. So ⟨Nᵀx, Nᵀx′⟩ = ⟨x, NNᵀx′⟩ = n⟨x, x′⟩, i.e. h_ℒ(Mφ, Mφ′) = n h_𝒫(φ, φ′). In Gram matrices, σ(M)ᵀ H_ℒ M = n H_𝒫, and
   σ(det M) · det M · det H_ℒ = n^r det H_𝒫.
   Both sides are non-zero. Taking v (and v ∘ σ = v): 2 v(det M) = r · v(n) = r · v_p(n), since K/Q_p is unramified. As v_p(n) is odd, **r is even.** ∎

*Remarks.*
- If χ is of symplectic type (indicator −1), β is alternating and h_𝒫 is alternating and non-degenerate, so r_χ is even. This is the general fact that a symplectic character occurs with even multiplicity in a real representation; it has nothing to do with planes.
- For a linear character χ, r_χ is the number of point orbits whose stabiliser lies in ker χ (the multiplicity of χ in the permutation character on G/H is 1 if H ≤ ker χ, else 0). The basis vectors of Λ_𝒫 are the functions g x_O ↦ χ(g) on such orbits O, of squared length |O|, and |det M|² = n^r ∏|O| / ∏|O′| over these point orbits O and line orbits O′. For χ = 1 this is Lemma P.

*Controls (computer).* Random subgroups G of PGL(3, q) and PΓL(3, q) with p = char(q) ∤ |G|, multiplicities computed from the fixed-point counts.
- q = 2, 3, 5, 7, 8, 11, 13 (v_p(q) = 1 or 3): 360 groups for linear characters, and 225 non-abelian groups of order 6 to 600 for all characters (character tables computed numerically), **585 groups**. All characters covered by the lemma had even multiplicity: 593 linear ones of the first set; in the second set 641 orthogonal (380 of degree ≥ 2), 134 complex p-self-conjugate (all of them linear; no example of degree ≥ 2 occurred) and 10 symplectic. For characters not covered by (a) or (b), odd multiplicities are common (4952 odd, 386 even; 1198 odd, 720 even): hypothesis (b) cannot be dropped.
- An independent program (own finite-field arithmetic, abelian groups ⟨g, poly(g)⟩ and dihedral groups in split and non-split tori, with point and line multiplicities checked equal): for q = 5, 7, 8, 11, 13, 27 all covered characters were even (119 real linear, 571 real of degree 2 of dihedral groups, 488 self-conjugate linear).
- **v_p(q) even, q = 4, 9, 25:** odd multiplicities occur even for covered characters (68 of 184, 76 of 176, 12 of 138). So the hypothesis "v_p(n) odd" is needed.
- Z₃ × Z₂² in PG(2, q) (diagonal Klein group and ρ = diag(1, 1, ω)): the formula of §2 gives r_χ = (q − 1)(q + 3)/12, which is 5 (odd) for q = 7 and 33 (odd) for q = 19. Here p = q ≡ 1 (mod 3), so (b) does not apply; for p ≡ 2 (mod 3) this group is not in PGL(3, q).

## 2. Theorem 11

*Proof.* Let G = ⟨ρ⟩ × V ≤ Aut Π, ρ of order 3, V ≅ Z₂² with involutions t₁, t₂, t₃.
- Involutions are elations (n = 20 is not a square; Baer). ρ commutes with an involution, so it is of Fano type (L1 of [`solvable.md`](solvable.md)): its fixed points and lines form a Fano subplane F, fix(ρ) = 7.
- The axis of t_i is fixed by ρ, so it is one of the 7 lines of F. ρt_i has order 6, and its fixed points are Fix(ρ) ∩ Fix(t_i) = F ∩ (axis of t_i): **fix(ρt_i) = fix(ρ²t_i) = 3.**
- Let χ be the linear character of order 3 trivial on V, ω = χ(ρ). Then
  Σ_g χ(g) fix(g) = 421 + 3 · 21 + (ω + ω²) · 7 + 3(ω + ω²) · 3 = 484 − 16 = 468, and **r_χ = 468/12 = 39**.
- 5 ∤ 12 and 5 ≡ −1 (mod 3), so χ̄ = χ⁵ and Lemma Q\*(b) applies with p = 5: r_χ is even. Contradiction. ∎

*Second count.* By the Remark in §1, r_χ is the number of point orbits whose stabiliser lies in V. All orbits: (421 + 3 · 21 + 2 · 7 + 6 · 3)/12 = 516/12 = 43 (odd, so Lemma P alone gives nothing). A stabiliser not in V contains ρ^{±1} (the only elements of order 3), so its orbit lies in F. ρ is trivial on F and V acts on F faithfully (a non-trivial elation does not fix a quadrangle) as a Klein group of PGL(3, 2): its orbits on the 7 points are 1 + 1 + 1 + 4 (common axis) or 1 + 2 + 2 + 2 (common centre), 4 in both cases. So r_χ = 43 − 4 = **39**.

*General form (same proof).* Let Π have order n, all involutions elations, and p ≡ 2 (mod 3) a prime with v_p(n) odd and p ∤ 12. If G = ⟨ρ⟩ × V ≅ Z₃ × Z₂² and the fixed points and lines of ρ form a subplane of order m, then
r_χ = (n² + n + 1 + 3(n + 1) − (m² + m + 1) − 3(m + 1))/12 = **(n − m)(n + m + 4)/12**
must be even. For n = 20, m = 2 it is 18 · 26/12 = 39.

## 3. Corollaries for n = 20

**11.1.** For ρ of Fano type, C(ρ) ≤ N(⟨ρ⟩), whose Sylow 2-subgroups have order ≤ 4 (Corollary 9.2 of [`parity.md`](parity.md)). Z₂² commuting with ρ is excluded by Theorem 11. So a Sylow 2-subgroup of C(ρ) is 1, Z₂ or Z₄.

**11.2.** Each of these groups contains Z₃ × Z₂²:
- (Z₃² × Z₂²) ⋊ Z₃ and Z₃² × Z₂² contain Z₃² × Z₂²;
- Z₃ × A₄ and Z₉ × Z₂² obviously;
- Z₂² ⋊ Z₉: a generator u acts on Z₂² through Aut(Z₂²) ≅ S₃, so u³ centralises Z₂².

**11.3.** Refining Corollary 9.4 of [`parity.md`](parity.md) (same notation: H a {2, 3}-subgroup, M = O₃(H), D = O₂(H)):

| M | H |
|---|---|
| 1 | a 2-group (list 9.1), A₄, SL(2, 3), 2O (48; excluded later by Theorem 16.2 of [`charparity2.md`](charparity2.md)), (Z₄ × Z₄) ⋊ Z₃ (48) |
| Z₃, antiflag type | Z₃, S₃ |
| Z₃, Fano type | Z₃, Z₆, Z₁₂, Z₃ ⋊ Z₄ |
| Z₉ | Z₉, Z₁₈, Z₃₆, Z₉ ⋊ Z₄ |
| Z₃², type α | T × D (D = 1, Z₂, Z₄), T ⋊ Z₄ (two actions) |
| Z₃², type β / γ; 3^{1+2}_+ | order 9 / ≤ 18 / 27 |

*Proof (changes to the table of 9.4).*
- **Z₃, Fano type.** H/M was 1, Z₂, Z₄, Z₂² or A₄. If H/M contains a Klein group, its preimage is M ⋊ V with V ≅ Z₂²; no involution inverts ρ (L2), so V centralises M: Z₃ × Z₂², excluded. So H/M is 1, Z₂ or Z₄, and |H| ≤ 12.
- **Z₉.** H = Z₉ × D or Z₉ ⋊ Z₄ with |D| ≤ 4; D = Z₂² gives Z₉ × Z₂² (11.2).
- **Z₃², type α.** All involutions lie in D, which centralises T (proof of Theorem 3 of [`solvable.md`](solvable.md)). The image of H in PGL(3, 2) was a 2-group of order ≤ 4 or A₄. Image Z₂² gives T × Z₂², and A₄ gives the group of order 108; both contain Z₃ × Z₂². Image Z₄: a Sylow 2-subgroup Z₄ whose involution centralises T, its generator acting on T as an element of GL(2, 3) of order ≤ 2.
- The other rows are unchanged.

So **|H| ≤ 48**, and |H| > 36 only for 2O and (Z₄ × Z₄) ⋊ Z₃. ∎

(2O is excluded by Theorem 16.2 of [`charparity2.md`](charparity2.md), with Lemma 16.1 there; the 2-groups of order 16 are restricted to Z₁₆, Q₁₆, Z₄ × Z₄, Z₄ ⋊ Z₄ by Proposition 14.1 there.)

**11.4.** Suppose τ ∈ Aut Π has order 7 and |G| = 126, G = Aut Π. By Theorem 7 of [`order7.md`](order7.md), ⟨τ⟩ ⊴ G, C = C_G(τ) is Z₇ or Z₂₁, and G/C embeds in Z₆; so C = ⟨τ⟩ × A ≅ Z₂₁ and G/C ≅ Z₆. A = ⟨a⟩ is of antiflag type (Step 1 there), and A = O₃(C) ⊴ G.
- An involution t does not centralise a (L1: a would be of Fano type), so it inverts a. It does not centralise τ (C has odd order).
- By Schur–Zassenhaus ⟨τ⟩ has a complement H of order 18. A ≤ H (A is a normal 3-subgroup), and H ∩ C = A, so H/A ≅ G/C ≅ Z₆. Take h ∈ H mapping to a generator. h² is a 3-element, and the Sylow 3-subgroup is elementary abelian (Theorem 7), so h⁶ = 1 and ⟨h⟩ ≅ Z₆ is a complement to A in H.
- h acts on ⟨τ⟩ with order 6; h³ is an involution, so it inverts a, and h² (a 3-element in the abelian Sylow 3-subgroup containing A) centralises a. So h inverts a.

Hence **G ≅ (Z₇ × Z₃) ⋊ Z₆** with this action, a single group. ∎

## 4. What removes what

A computer check (not included here) applied to candidate groups all the necessary conditions at once: fixed-point counts allowed by the type tables of [`sylow.md`](sylow.md) (with f(g) ≤ f(g^k), f(g) ≡ f(g^q) mod q for primes q), non-negative integral multiplicities of all characters, an odd number of orbits (Corollary P1), and the parities of Lemma Q\*. Among the candidate {2, 3}-groups and groups with an element of order 7 it found contradictions for:
- **by Lemma Q\* (new):** Z₃ × Z₂², Z₉ × Z₂², Z₃² × Z₂² (Theorem 11 and 11.2);
- **by earlier results, without Lemma Q\*:** Z₁₄, Z₄₂, Z₂ × F₂₁, Z₇ × S₃, Z₆ × F₂₁ (all contain Z₁₄; a collineation of order 14 would have f ≤ fix(τ) = 1, f ≡ 21 ≡ 0 mod 7, f odd: no value; also item 4 of Theorem S in [`sylow.md`](sylow.md)), and Z₃ × D₁₄, Z₃ × F₄₂ (an element of order 3 commuting with τ is of antiflag type, Step 1 of [`order7.md`](order7.md), but commuting with an involution it is of Fano type, L1).

No contradiction was found for: the 2-groups of list 9.1, Z₆, S₃, Z₁₂, Z₃ ⋊ Z₄, A₄, SL(2, 3), 2O, (Z₄ × Z₄) ⋊ Z₃, Z₁₈, Z₃₆, Z₉ ⋊ Z₄, Z₃², Z₃² × Z₂, Z₃² × Z₄, the two Z₃² ⋊ Z₄, Z₃ × S₃, D₁₄, Z₂₁, F₂₁, F₄₂, D₄₂, Z₃ × F₂₁, (Z₇ × Z₃) ⋊ Z₆, Z₁₉ ⋊ Z₃, Z₁₉ ⋊ Z₉. For cyclic groups the point and line orbit structures coincide, so the explicit linear-character form of §1 gives nothing new.

Later results remove some of these: Z₈ × Z₂, M₁₆ and Z₂ × Q₈ (Proposition 14.1 of [`charparity2.md`](charparity2.md)), 2O (Theorem 16.2 there), D₄₂ and (Z₇ × Z₃) ⋊ Z₆ (Theorem D′ in §8 of [`solvable.md`](solvable.md)). For Z₁₉ ⋊ Z₉ see the Remark after Proposition 5 of [`solvable.md`](solvable.md).

## References

- D. R. Hughes, Collineations and generalized incidence matrices, Trans. Amer. Math. Soc. 86 (1957) 284–296.
- E. S. Lander, Symmetric designs and self-dual codes, J. London Math. Soc. (2) 24 (1981) 193–204 (abstract only).
- E. S. Lander, Symmetric Designs: An Algebraic Approach, Cambridge University Press, 1983 (read in part: pp. 95–99 and 102–103 of Chapter 3).
- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
