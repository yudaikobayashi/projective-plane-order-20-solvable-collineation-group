# Collineations of order 7 of a projective plane of order 20

Π is a projective plane of order 20 and G = Aut Π. We use the results of [`sylow.md`](sylow.md) (Theorem S and its lemmas) and Proposition H7 of [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md).

## Main theorem

**Theorem 7.** Suppose Π has a collineation τ of order 7, with fixed antiflag (P, L) (Lemma 2 of [`sylow.md`](sylow.md)). Then:

- ⟨τ⟩ is normal in G, and G fixes P and L;
- C_G(τ) is Z₇ or Z₂₁, and G/C_G(τ) embeds in Aut(Z₇) ≅ Z₆;
- |G| divides 126 = 2 · 3² · 7, and the Sylow 3-subgroup of G is elementary abelian.

In particular G is solvable, and if N_G(⟨τ⟩) = C_G(τ), then G ≅ Z₇ or Z₂₁.

*Later refinement.* |G| = 126 is excluded: the only candidate, (Z₇ × Z₃) ⋊ Z₆ (Corollary 11.4 of [`charparity.md`](charparity.md)), contains D₄₂, which does not occur (Theorem D′ in §8 of [`solvable.md`](solvable.md), by hand + computer). So G is Z₇, D₁₄, Z₂₁, F₂₁, F₄₂ or Z₃ × F₂₁ (Corollary D′ there), of order ≤ 63. Z₃ × F₂₁ does not occur either (Theorem Z of [`z3xf21.md`](z3xf21.md), by hand + computer). So G is Z₇, D₁₄, Z₂₁, F₂₁ or F₄₂, |G| ≤ 42. (An earlier version added "with Janko–van Trung 1980 (no F₄₂), |G| ≤ 21"; that was a misreading, their group of order 42 is D₄₂.) F₄₂ does not occur either (Theorem F42 of [`f42.md`](f42.md), by hand + computer), so G is Z₇, D₁₄, Z₂₁ or F₂₁, |G| ≤ 21.

Along the way: **G has no subgroup isomorphic to PSL(2, 7) or A₇** (Proposition 19; by hand, no computation).

**Dependence.**
- **One computer result:** Proposition H7 of [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md), *no homology of order 19 commutes with a collineation of order 7*. It was found by two independently written programs ([`../code/z133/`](../code/z133/)); our confidence in it is 97%. It replaces Kramer 1985 (no homology of order 19 at all, by computer, known to us only from its zbMATH review), which is no longer used.
- The list of simple groups (Lemma 16, §5) depends on the **classification of finite simple groups (CFSG)**.
- Otherwise only [`sylow.md`](sylow.md): Theorem S.1, Lemma 2, Lemma 13, Theorem 14 Step 1, Proposition 11.

**Confidence: 90%** for Theorem 7 (our own estimate after independent re-derivations; not peer reviewed). Lemma 18: 97%. Proposition 19: 95%.

## 1. The centraliser of τ

**Step 1.** C_G(τ) is Z₇ or Z₂₁.

*Proof.*
- Every element of C_G(τ) fixes P and L (the only fixed point and fixed line of τ).
- C_G(τ) has no element of order 2 or 5 (Proposition 11 of [`sylow.md`](sylow.md)).
- An element of order 19 in C_G(τ) would be a homology with centre P and axis L (Proposition 11). **Proposition H7 excludes it.**
- No other prime divides |G| (Theorem S.1).
- **Order 3.** Let ρ ∈ C_G(τ) have order 3. If ρ is of Fano type, then P ∈ F = Fix(ρ), and τ acts on F as an element of PGL(3, 2) fixing P. An element of order 7 of PGL(3, 2) fixes no point of F, so τ acts trivially on F and fixes 7 points. But f(τ) = 1. So **ρ is of antiflag type, with antiflag (P, L).**
- **Sylow 3.** Let A be a Sylow 3-subgroup of C_G(τ). Every non-trivial element of A has a power of order 3 in C_G(τ), which fixes no point of L. So A is semiregular on the 21 points of L, and |A| ≤ 3.
- The Sylow 7-subgroup has order 7 (Theorem S.1). So |C_G(τ)| ∈ {7, 21}. τ is central in C_G(τ) and C_G(τ)/⟨τ⟩ is cyclic, so C_G(τ) is abelian: Z₇ or Z₂₁. ∎

## 2. Commuting elations, and Lemma S3

**Lemma 17 (commuting elations).** Let t₁, t₂ be commuting involutions (elations) with centres C₁, C₂ and axes a₁, a₂. Then a₁ = a₂ or C₁ = C₂. Consequently a Klein four-group V = {1, t₁, t₂, t₃} of G is of one of three types:
- **(K)** common axis, three distinct centres;
- **(K′)** common centre, three distinct axes;
- **(Z)** common centre and common axis.

*Proof.*
- t₂ fixes C₁, so C₁ ∈ a₂. t₁ fixes C₂, so C₂ ∈ a₁. Also C₁ ∈ a₁, C₂ ∈ a₂.
- If C₁ ≠ C₂, then a₁ and a₂ both contain C₁ and C₂, so a₁ = a₂.
- For V: the elations with axis a (with 1) form a group, and so do those with centre C. If t₁, t₂ have axis a and centres C₁ ≠ C₂, then t₃ = t₁t₂ has axis a, and its centre is neither C₁ (else t₂ = t₁t₃ has centre C₁) nor C₂. This is (K). Dually (K′). If t₁, t₂ share centre and axis, so does t₃: (Z). ∎

**Lemma 18 (Lemma S3).** An involution t does not invert an element ρ of order 3 of Fano type (tρt = ρ⁻¹ is impossible).

*Proof.*
- t normalises ⟨ρ⟩, so it preserves the Fano subplane F = Fix(ρ).
- t is an elation; its fixed points are collinear and F contains a quadrangle, so t acts on F as an involution of PGL(3, 2). Such an involution is an elation of F: it fixes the 3 lines of F through a point z ∈ F.
- These are 3 distinct lines of Π fixed by t, so they pass through the centre c of t. Hence z = c, c ∈ F, and ρ fixes c.
- Put t′ = ρtρ⁻¹, an elation with centre ρ(c) = c. From tρt = ρ⁻¹: t′ = tρ ≠ t and tt′ = ρ.
- The elations with centre c fix every line through c, so ρ = tt′ fixes all 21 lines through c. But a Fano-type element fixes exactly 3 lines through each of its fixed points. Contradiction. ∎

*Control.* In PG(2, 8) the elements of order 3 of Fano type are the field automorphisms. A computation over the 657 elations of PG(2, 8) found none inverting the Frobenius map x ↦ x², and the 21 commuting with it have their centres in its fixed PG(2, 2). (They are not inverted by anything: φ and φ⁻¹ lie in different cosets of PGL(3, 8) in PΓL(3, 8).)

## 3. No PSL(2, 7)

**Proposition 19.** G has no subgroup isomorphic to PSL(2, 7). Hence none isomorphic to A₇ (which contains PSL(2, 7)).

*Proof.* Let H ≅ PSL(2, 7), H ≤ G. We use standard facts on PSL(2, 7): its maximal subgroups are S₄ (two classes) and F₂₁ = Z₇ ⋊ Z₃; the centraliser of an involution is D₈, which contains exactly two Klein four-groups; the normaliser of a subgroup of order 3 is S₃; an element of order 3 normalises exactly 2 of the 8 Sylow 7-subgroups (it fixes 2 points of PG(1, 7)).

Let τ ∈ H have order 7, with fixed point P. N_H(⟨τ⟩) ≅ F₂₁ preserves Fix(τ) = {P}, so H_P ⊇ F₂₁, and H_P = F₂₁ or H.

**Case H_P = H.** Every involution of H fixes P, so its axis passes through P.
- Let z be an involution and D = C_H(z) ≅ D₈. Apply Theorem 14 Step 1 of [`sylow.md`](sylow.md) to D (z is central): every involution of D lies in K = D ∩ E(ℓ_z) or K′ (elations of D with centre C_z), and |K|, |K′| ≤ 4 (Lemma 13).
- Each Klein group V_i = ⟨z, a⟩ of D (a non-central) lies in K or in K′, whichever contains a. The two Klein groups generate D (order 8 > 4), so they are not in the same one. So one Klein group is K and the other is K′, and neither lies in both (else the other would share its K or K′). By Lemma 17, one has type (K) and the other type (K′).
- Apply this to D_a = C_H(a) for each involution a: some Klein group of D_a containing a has type (K′), with common centre c_a = centre of a, and three distinct axes. These three axes pass through c_a and through P, so c_a = P.
- So every involution has centre P. But the Klein group of type (K) in D has three distinct centres. Contradiction.

**Case H_P = F₂₁.** The 8 Sylow 7-subgroups ⟨τ_x⟩ have fixed points P_x with stabiliser N_H(⟨τ_x⟩), so the P_x are distinct.
- An element ρ of order 3 normalises two of them, so it fixes P_x ≠ P_y. By Lemma 2 of [`sylow.md`](sylow.md), ρ is of Fano type.
- N_H(⟨ρ⟩) ≅ S₃, so an involution of H inverts ρ. This contradicts Lemma 18. ∎

## 4. Proof of Theorem 7

**Step 2.** Let O be the largest normal subgroup of G of order prime to 7. Then O = 1, or O = ⟨σ⟩ ≅ Z₃ with σ of antiflag type (P, L) commuting with τ.

*Proof.*
- For each prime p, the number of Sylow p-subgroups of O divides |O|, so it is prime to 7. Hence τ normalises a Sylow p-subgroup S_p of O.
- ⟨τ⟩ acts on S_p ∖ C_{S_p}(τ) with orbits of length 7, so **|S_p| ≡ |C_{S_p}(τ)| (mod 7)**. Also C_{S_p}(τ) ≤ C_G(τ) (Step 1).
- **p = 2.** C_{S_2}(τ) = 1, so |S_2| ≡ 1 (mod 7). As |S_2| ≤ 16 (Theorem 14), |S_2| ∈ {1, 8}.
  - If |S_2| = 8, its 7 non-identity elements form one ⟨τ⟩-orbit, so they all have the same order, and S_2 ≅ Z₂³ has 7 involutions.
  - But **a 2-subgroup of G has at most 5 involutions**: by Theorem 14 Step 1 every involution lies in K or K′, by Lemma 13 |K|, |K′| ≤ 4, and both contain z. So there are at most 3 + 3 − 1 = 5. Contradiction.
- **p = 5.** C_{S_5}(τ) = 1, and 5 ≡ 5, 25 ≡ 4 (mod 7). As |S_5| ≤ 25, S_5 = 1.
- **p = 19.** C_{S_19}(τ) = 1 (Step 1), and 19 ≡ 5 (mod 7). As |S_19| ≤ 19, S_19 = 1.
- **p = 3.** |C_{S_3}(τ)| ≤ 3, and 3^b ≡ 1, 3, 2, 6 (mod 7) for b = 0, 1, 2, 3. As |S_3| ≤ 27, either S_3 = 1, or |S_3| = 3 and τ centralises S_3.
- No other prime divides |G|. So O = 1 or O = ⟨σ⟩ ≅ Z₃ commuting with τ, and σ has antiflag (P, L) by Step 1. ∎

**Step 3.** Put Ḡ = G/O. Ḡ has no non-trivial normal subgroup of order prime to 7. So a minimal normal subgroup N̄ of Ḡ has order divisible by 7, and is characteristically simple:
- elementary abelian, hence of order 7 (the Sylow 7-subgroup has order 7); or
- T^k with T non-abelian simple; 7^k divides |G|, so k = 1, and 7 | |T|, |T| divides |G|.

**Case N̄ ≅ T non-abelian simple: impossible.**
- By Lemma 16, T ∈ {PSL(2, 7), PSL(2, 8), A₇}.
- **O = 1.** Suppose O = ⟨σ⟩ ≅ Z₃. C_G(σ) has index ≤ 2 in G (Aut Z₃ ≅ Z₂). Its image in Ḡ meets T in a subgroup of index ≤ 2, which is T. So the preimage of T, which has even order, lies in C_G(σ)O = C_G(σ). Take an involution ι there: an elation commuting with σ. σ fixes the centre and the axis of ι; its only fixed point is P and its only fixed line is L, so the centre is P and the axis is L. But the centre lies on the axis, and P ∉ L. Contradiction.
- So T is a subgroup of G. PSL(2, 8) has a Sylow 2-subgroup Z₂³ with 7 > 5 involutions (Step 2). PSL(2, 7) and A₇ are excluded by Proposition 19. Contradiction.

**Case N̄ ≅ Z₇.**
- Its preimage M is normal in G and contains a Sylow 7-subgroup; replacing τ by a conjugate, M = O⟨τ⟩.
- O is 1 or centralised by τ (Step 2), so M = O × ⟨τ⟩ is abelian. ⟨τ⟩ is its Sylow 7-subgroup, characteristic in M ⊴ G. So **⟨τ⟩ ⊴ G**.
- G permutes Fix(τ), so it fixes P and L.
- G/C_G(τ) embeds in Aut(Z₇) ≅ Z₆, and |C_G(τ)| divides 21 (Step 1). So |G| divides 126.
- **Sylow 3 is elementary abelian.** Let g be a 3-element of G. Its image in Z₆ has order ≤ 3, so g³ ∈ C_G(τ). If g had order 9, then g³ would have antiflag (P, L) (Step 1). Every non-trivial subgroup of ⟨g⟩ contains ⟨g³⟩, which fixes no point of L, so ⟨g⟩ would be semiregular on the 21 points of L. But 9 ∤ 21. So the Sylow 3-subgroup (order ≤ 9) has exponent 3.
- |G| divides 126 and 4 ∤ 126, so G is solvable (a non-abelian simple section would have order divisible by 4). If N_G(⟨τ⟩) = C_G(τ), then G = C_G(τ). ∎

## 5. Simple groups whose order divides |G|

By Theorem S.1, |T| divides 2⁴ · 3³ · 5² · 7 · 19 = 1,436,400.

**Lemma 16 (uses CFSG).** The non-abelian simple groups whose order divides 2⁴ · 3³ · 5² · 7 · 19 are A₅ (60), PSL(2, 7) ≅ PSL(3, 2) (168), A₆ (360), PSL(2, 8) (504), A₇ (2520), PSL(2, 19) (3420). Those of order divisible by 7 are PSL(2, 7), PSL(2, 8), A₇.

*How the list is made.* By CFSG, T is alternating, of Lie type, or sporadic.

| family | order | survivors |
|---|---|---|
| A_m (m ≥ 5) | m!/2 | m = 5, 6, 7. For m ≥ 8, 2⁶ divides m!/2. |
| PSL(2, q) | q(q² − 1)/gcd(2, q − 1) | q must be a power of 2, 3, 5, 7 or 19 with q ≤ 2⁴, 3³, 5², 7, 19. Checking q = 4, 5, 7, 8, 9, 16, 19, 25, 27: only q = 4, 5 (≅ A₅), 7, 8, 9 (≅ A₆), 19 survive. (16: 17 divides; 25: 13; 27: 13.) |
| other Lie type in characteristic p, over F_q | divisible by q^N, N = number of positive roots, N ≥ 3 except Sz(q) (N = 2, q = 2^{2e+1} ≥ 8) | Sz(q): 2⁶ divides. Otherwise q^N ≤ the p-part forces q^N ∈ {2³, 2⁴, 3³}: PSL(3, 2) ≅ PSL(2, 7); PSU(3, 2), PSp(4, 2) ≅ S₆ are not simple (PSp(4, 2)′ ≅ A₆); PSL(3, 3) (5616 = 2⁴ · 3³ · 13) and PSU(3, 3) (6048 = 2⁵ · 3³ · 7) fail. |
| sporadic, and the Tits group ²F₄(2)′ | — | every one has order divisible by 11 or by 2⁷. None. |

We also generated the list by computer from the standard order formulas of all families (not in this repository); it agrees.

*What the list depends on.* Theorem S.1 in full: the bounds 2⁴ and 5² remove PSU(3, 3), A₈, PSL(3, 4) (2-part) and PSU(3, 5) (5³); the absence of 11, 13, 17 and primes ≥ 23 removes PSL(2, 13), PSL(2, 27), PSL(2, 16), J₁ and others.

## References

- Finite simple groups: the classification (CFSG) and the standard order formulas; for subgroups, automorphism groups and Sylow 2-subgroups of PSL(2, 7), PSL(2, 8), A₇, see the ATLAS of Finite Groups (Conway et al., 1985).
