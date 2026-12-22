# The collineation group of a plane of order 20 is solvable

Π is a projective plane of order 20 and G = Aut Π. We use [`sylow.md`](sylow.md), [`order7.md`](order7.md), [`nonsolvable.md`](nonsolvable.md), [`sl25.md`](sl25.md), and from the other repository [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md), [`homology19_group.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19_group.md), [`order19_normalizer.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order19_normalizer.md) and [`order3.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order3.md); the orders 400 and 200 are removed in [`order400.md`](order400.md) and [`order200.md`](order200.md), the group 2O in [`charparity2.md`](charparity2.md), the group of order 126 in §8 below (Theorem D′), and Z₃ × F₂₁ in [`z3xf21.md`](z3xf21.md) (Theorem Z).

Notation (Lemma 2 of [`sylow.md`](sylow.md) and its Remark): an element τ of order 5 has all its fixed points on a line l_τ and all its fixed lines through a point c_τ ∈ l_τ; it fixes f_τ = 1 + 5a_τ points, a_τ ∈ {0, 1, 2, 3, 4} (a = 0: a flag; a = 4: an elation). An element of order 3 is of antiflag type (one fixed point, one fixed line) or of Fano type (a fixed Fano subplane). Involutions are elations.

## Main results

**Theorem A.** Aut Π is solvable.

*Proof.* If not, it contains SL(2, 5) (Theorem N2 of [`nonsolvable.md`](nonsolvable.md)), which is impossible (Theorem SL of [`sl25.md`](sl25.md)). ∎

**Theorem B.** 15 does not divide |G|, and one of the following holds.

| case | \|G\| | where |
|---|---|---|
| 7 divides \|G\| | G is Z₇, D₁₄, Z₂₁ or F₂₁, so \|G\| ≤ 21 | Theorem 7 of [`order7.md`](order7.md); Corollary 11.4 of [`charparity.md`](charparity.md); Theorem D′ (§8 below); Theorem Z of [`z3xf21.md`](z3xf21.md); Theorem F42 of [`f42.md`](f42.md) |
| an element of order 19 of triangle type | G ≅ Z₁₉ | Proposition 5 below (Theorem 8 of [`order19_normalizer.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order19_normalizer.md)) |
| a homology of order 19 | G ≅ Z₁₉ | Proposition 6′ below (Theorem H of [`homology19_group.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19_group.md)) |
| otherwise, a {2, 3}-group | order ≤ 48; order > 36 only for (Z₄ × Z₄) ⋊ Z₃ (order 48) | Theorem 3 below, refined in Corollary 9.4 of [`parity.md`](parity.md), Corollary 11.3 of [`charparity.md`](charparity.md) and Theorem 16.2 of [`charparity2.md`](charparity2.md) (no 2O) |
| otherwise, a {2, 5}-group | divides 400, and \|G\| ≠ 400, 200; so \|G\| ≤ 100; the Sylow 5-subgroup is normal | Theorem 4 below; Theorem 12 of [`order400.md`](order400.md); Theorem 12.5 of [`order200.md`](order200.md) |

In particular: **either G ≅ Z₁₉, or 19 ∤ |G| and |G| ≤ 100.** So |Aut Π| ≤ 100 for every plane of order 20 (lowered to 50 by Theorem H100c of [`h100c.md`](h100c.md), with Theorem Z10 of [`z10.md`](z10.md) and Proposition 100a of [`order4.md`](order4.md)). Kramer 1985 (no homology of order 19, by computer) is not used.

(Without the computer results of [`order3.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order3.md) and [`homology19_group.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19_group.md), the arguments of §5–§6 below give |G| dividing 171 in the triangle case and |G| ≤ 760 in the homology case.)

This improves the bound 2⁴ · 3³ · 5² · 7 · 19 = 1,436,400 of [`sylow.md`](sylow.md). Without the computer results on the orders 400 and 200, the {2, 5}-bound is 400 (Theorem 4); without Theorem D′, the bound in the case 7 is 126; without Theorem Z it is 63.

**Dependence and confidence** (our own estimates after independent re-derivations; not peer reviewed).

| result | confidence | uses |
|---|---|---|
| Theorem A | 90% | N2 (CFSG, Sylow bounds, GJ 2003), Theorem SL. No computer, no Kramer |
| Proposition 1 (no element of order 15) | 97% | Lemma 2 of sylow.md |
| Proposition 2 (Z₅²), Theorem G3 | 95%, 93% | by hand |
| Theorem 3 ({2, 3}-groups) | 92% (refinement 9.4: 90%; 11.3: 93%; no 2O: 95%) | Sylow 3 shapes, Lemma 18 (S3); refinements: Theorem 9 of parity.md (no D₈), Theorem 11 of charparity.md (no Z₃ × Z₂²), Theorem 16.2 of charparity2.md (no 2O) |
| Theorem 4 ({2, 5}-groups) | 95% | Theorem 14 (≤ 5 involutions) |
| Theorem 12 of order400.md (no order 400) | 95% | Theorem 4, Lemma 4.1, Proposition 2; computer (two independent programs) |
| Theorem 12.5 of order200.md (no order 200) | 95% | Lemma 12.1, Lemma 4.1, Proposition 2, Lemma P; computer (two independent programs) |
| Proposition 5 (triangle type) | 92% | Theorem 8 of order19_normalizer.md: Theorem 6 there, Theorem D (d19.md, includes a computer result), Theorem T3 (order3.md, computer) |
| Proposition 6 (homology) | 93% | Theorem 19h, which uses Proposition H7 (computer) for the bound |
| Corollary 6′ (homology, ≤ 760) | as Proposition 6 and Corollary 11.3 | a direct consequence of them and Theorem A |
| Proposition 6′ (homology, G ≅ Z₁₉) | 88% | Theorem H of homology19_group.md: Theorem 19h, H7, Theorem 9 of sylow.md, Baer 1946 (polarities), two computer searches |
| Theorem Z (no Z₃ × F₂₁) | 85% | Theorem 7 of order7.md; hand arguments and computer searches in z3xf21.md (31 row-0 classes by one program family; class 28 by hand + enumeration, two implementations for condition T) |
| Theorem D′ (no D₄₂; no group of order 126) | 94% | Theorem 1 of the dihedral-groups repository (by hand, 97%) and its search for N = Z₂₁ (computer, two independent programs); Theorem 7 of order7.md |
| Theorem B as a whole | 85% (the bound 63 in the case 7; the refinement to 42 or 21 is as Theorem Z, 85%) | all of the above; the case 7 uses Proposition H7 and the searches of Theorems D′ and Z (computer); the bound 100 uses Theorems 12 and 12.5 (computer); the case 19 uses the computer searches of order3.md and homology19_group.md |

## 1. No element of order 15

**Proposition 1.** An element ρ of order 3 and an element τ of order 5 do not commute.

*Proof.* c_τ and l_τ are determined by τ (for a flag, the fixed point and line; otherwise the line through ≥ 2 fixed points and the point on ≥ 2 fixed lines). If ρ commutes with τ, it fixes c_τ and l_τ.
- ρ of antiflag type (P, L): then c_τ = P and l_τ = L, but c_τ ∈ l_τ and P ∉ L.
- ρ of Fano type: τ acts on F = Fix(ρ) through PGL(3, 2), of order 168, prime to 5. So τ fixes F pointwise, a quadrangle; but the fixed points of τ are collinear. ∎

*Remark.* PG(2, 16) has elements of order 15; there the elements of order 5 are of another type (fixing a triangle). The proof uses the type table for n = 20.

## 2. Z₅²

**Proposition 2.** Let T ≅ Z₅² ≤ G, with subgroups U₁, …, U₆ of order 5 and their (c_j, l_j, a_j). Then T fixes exactly one point c and one line l, c ∈ l, all c_j = c and l_j = l, and **Σ_j a_j = 4**. T has 4 orbits of length 5 on l ∖ {c} and is semiregular off l; dually.

*Proof.*
1. T is abelian, so τ_i fixes c_j and l_j: c_j ∈ l_i and c_i ∈ l_j for all i, j. If c_i ≠ c_j, then l_i = l_j = c_ic_j. Hence all l_j are equal or all c_j are equal (if l_i ≠ l_j, then c_i = c_j = c, and any c_k ≠ c would force l_k = l_i and l_k = l_j). The statement is self-dual, so let all l_j = l.
2. T acts on the 21 points of l with orbits of length 1 or 5. A non-identity element of U_j fixes f_j = 1 + 5a_j points, all on l. Put A = Σ a_j. Burnside: the number of orbits is (21 + 4Σf_j)/25 = (9 + 4A)/5, so A ≡ 4 (mod 5). The number x of fixed points and y of orbits of length 5 satisfy x + 5y = 21, so **x = A − 3, y = (24 − A)/5**.
3. Let R ∈ l be fixed by T. T acts on the 20 lines ≠ l through R. If an element of U_j fixes such a line m, then m passes through c_j ∈ l, so c_j = R; then each non-identity element of U_j fixes f_j − 1 = 5a_j of these lines. Burnside: (20 + 4 · Σ_{c_j = R} 5a_j)/25 is an integer, so **Σ_{c_j = R} a_j ≡ 4 (mod 5)**, in particular ≥ 4.
4. Summing over the x fixed points: A ≥ 4x = 4(A − 3), so A ≤ 4. With A ≡ 4 and A ≥ 4: A = 4, x = 1, y = 4. Each c_j is a fixed point of T on l, so all c_j = c. All fixed points of T are fixed by U₁, hence on l, so c is the only one.
5. Now all c_j are equal, and the dual argument shows that l is the only fixed line. ∎

Possible (a_j): (4,0,0,0,0,0), (3,1,0,…), (2,2,0,…), (2,1,1,0,…), (1,1,1,1,0,0).

**Theorem G3 (general form).** Let p be an odd prime, n = pr with 2 ≤ r < p. In a projective plane of order n, a subgroup T ≅ Z_p² of collineations fixes exactly one point c and one line l, c ∈ l; its p + 1 subgroups U_j of order p all have (c_j, l_j) = (c, l), fix f_j = 1 + p a_j points (0 ≤ a_j ≤ r), and **Σ_j a_j = r**.

*Proof.* As above. (For p ∤ r, p² > n, the fixed points of an element of order p are collinear and its fixed lines concurrent, at a point c_τ ∈ l_τ.) On l the orbits have length 1 or p (n + 1 < p²). Burnside gives A ≡ r (mod p), x = A − r + 1, y = ((p + 1)r − A)/p; at a fixed point R ∈ l, Σ_{c_j = R} a_j ≡ r (mod p), hence ≥ r. So A ≥ xr = (A − r + 1)r, i.e. A(r − 1) ≤ r(r − 1), and A ≤ r as r ≥ 2. With A ≡ r and x ≥ 1, A = r and x = 1. ∎

- Examples: (n, p) = (20, 5): Σ a_j = 4. (26, 13): Σ a_j = 2. (28, 7): Σ a_j = 4.
- Control (computer): for r = 1 (PG(2, p), p = 3, 5, 7), all Z_p² in a Sylow p-subgroup (4, 6, 8 of them) satisfy every identity used in the proof. For r = 1 the final inequality says nothing, consistent with the types (1, 1, …, 1) that occur there.

**Proposition 2′.** An element of order 3 does not normalise a subgroup T ≅ Z₅².

*Proof.* If it acts trivially, there is an element of order 15 (Proposition 1). Otherwise it acts as an element of order 3 of GL(2, 5). x² + x + 1 is irreducible over F₅, so there is no invariant 1-space, and the 6 subgroups fall into two orbits of length 3. Conjugate subgroups have the same a_j, so Σ a_j is a multiple of 3, not 4. ∎

**Corollary 2″.** 15 does not divide the order of any solvable subgroup H of G; in particular (Theorem A) 15 ∤ |G|.

*Proof.* Otherwise H has a Hall {3, 5}-subgroup K of order 3^a 5^b (1 ≤ a ≤ 3, 1 ≤ b ≤ 2). The number of its Sylow 5-subgroups divides 3^a ∈ {3, 9, 27} and is ≡ 1 (mod 5), so it is 1: K = P ⋊ S. If P is Z₅ or Z₂₅, |Aut P| is 4 or 20, so S centralises P: an element of order 15. If P ≅ Z₅², an element of order 3 normalises it, contradicting Proposition 2′. ∎

## 3. {2, 3}-groups

Facts used:
- (L1) An element of order 3 commuting with an involution is of Fano type (for antiflag type (P, L), the involution's centre would be P and its axis L, but the centre is on the axis).
- (L2) An involution does not invert an element of Fano type (Lemma 18 of [`order7.md`](order7.md)).
- (L3) For ρ of Fano type with F = Fix(ρ): the elements fixing F pointwise form a 3-group T_F of order ≤ 9 (an element of prime order fixing a quadrangle is of Fano type; Proposition 8 of [`sylow.md`](sylow.md)). N_G(⟨ρ⟩)/(N ∩ T_F) embeds in PGL(3, 2). In PGL(3, 2) the element orders are 1, 2, 3, 4, 7, an element of order 3 has centraliser Z₃, and the Sylow 2-subgroup is D₈.
- (L4) A subgroup Z₃² is of one of three types: (α) all 8 non-identity elements of Fano type with the same F; (β) all of Fano type, with 4 different subplanes F_i meeting in one point; (γ) one subgroup of Fano type and three of antiflag type (with a common antiflag).
  *Proof.* Burnside on the 421 points: (421 + 7k + (8 − k))/9 is an integer, where k is the number of Fano-type elements; so k ≡ 2 (mod 3), and k ∈ {2, 8} (k is even). For k = 8: if σ₂ acts trivially on F₁ then F₂ = F₁ (α); otherwise its only fixed point in F₁ is common to all (β). For k = 2: (γ).
- In 3^{1+2}_+ (Theorem 9 of [`sylow.md`](sylow.md)) the four subgroups Z₃² are: one of type α (T), one of type γ, two of type β.

**Theorem 3.** Let H ≤ G be a {2, 3}-group. Then |H| divides 48, 72 or 108. (Corollary 9.4 of [`parity.md`](parity.md) sharpens this, using that there is no D₈: |H| ≤ 36, or H is one of two groups of order 48 or one group of order 108. Corollary 11.3 of [`charparity.md`](charparity.md), using that there is no Z₃ × Z₂², removes the group of order 108: |H| ≤ 48. Theorem 16.2 of [`charparity2.md`](charparity2.md) removes 2O: order 48 only for (Z₄ × Z₄) ⋊ Z₃.) More precisely, with M = O₃(H) and D = O₂(H):

| M | conclusion |
|---|---|
| 1 | H/D is 1, Z₃ or S₃; \|H\| divides 48 |
| Z₃, antiflag type | H is Z₃ or S₃ |
| Z₃, Fano type | H/M ≤ PGL(3, 2); \|H\| divides 72 |
| Z₉ | \|H\| divides 72 |
| Z₃², type α | H/M is a 2-group (in D₈) or A₄; \|H\| divides 72 or 108 |
| Z₃², type β | H = M |
| Z₃², type γ | \|H\| divides 18 |
| 3^{1+2}_+ | H = M |

*Proof.* H is solvable (Burnside's p^a q^b theorem), so C_H(F(H)) ≤ F(H) = D × M. The Sylow 2-subgroup has order ≤ 16 with at most 5 involutions ([`sylow.md`](sylow.md), Step 2 of [`order7.md`](order7.md)).
- **M = 1.** C_H(D) ≤ D. H/D acts faithfully on D/Φ(D) ≅ F₂^d (automorphisms of a 2-group trivial on the Frattini quotient form a 2-group). d ≤ 3, since Z₂⁴ has 15 involutions. H/D ≤ GL(3, 2) is a {2, 3}-group with O₂ = 1: 1, Z₃ or S₃. The 2-part of |H| is ≤ 16, so |H| divides 48.
- **M = ⟨ρ⟩, antiflag type.** D commutes with M, so D = 1 by (L1). C_H(M) = M, and H/M ≤ Aut Z₃ = Z₂.
- **M = ⟨ρ⟩, Fano type.** H acts on F; the kernel is a normal 3-subgroup, inside M. H/M ≤ PGL(3, 2) has {2, 3}-order dividing 24.
- **M = ⟨u⟩ ≅ Z₉.** σ = u³ is of Fano type (Lemma 7 of [`sylow.md`](sylow.md)). The Sylow 3-subgroup is M (a group of order 27 here has exponent 3). The kernel on F is ⟨σ⟩ or M, and the quotient lies in PGL(3, 2). The 3-part is 9 and the 2-part ≤ 8: |H| divides 72.
- **Z₃², α.** The group fixing F pointwise is M, and H/M ≤ PGL(3, 2). An involution cannot invert any element of M (L2), so it centralises M (an involution of GL(2, 3) without eigenvalue −1 is trivial). C_H(M) = M × D (its Sylow 3 is M, since 3^{1+2}_+ is non-abelian), so all involutions of H lie in D. In J = H/M all involutions lie in O₂(J), and O₃(J) = 1. The {2, 3}-subgroups of PGL(3, 2) (order dividing 24) with this property are the 2-groups and A₄. So |H| = 9 · 2^a (a ≤ 3) or 108.
- **Z₃², β.** An involution of D would commute with σ₁, σ₂ and act on F₁ as an involution commuting with an element of order 3 of PGL(3, 2), whose centraliser is Z₃. So D = 1 and C_H(M) = M. An involution of H acts faithfully on M with an eigenvalue −1, so it inverts a Fano-type element, contradicting (L2). So |H| is odd, and H = M.
- **Z₃², γ.** D commutes with antiflag-type elements, so D = 1 (L1), C_H(M) = M. H preserves the unique Fano-type subgroup ⟨ρ⟩, so H/M lies in a Borel subgroup of GL(2, 3) (order 12, Sylow 2-subgroup Z₂²) and is a 2-group (O₃ = 1). An involution cannot invert ρ, so it acts as diag(1, −1): |H/M| ≤ 2.
- **3^{1+2}_+.** H preserves T (type α) and the subgroup of type γ. An involution t commutes with Z(M) = ⟨σ⟩ (Fano type, L2), so it acts on M/Z(M) with determinant 1 and two invariant lines: as ±1. As −1 it inverts the Fano-type elements of T; as +1 it centralises M (coprime action), including antiflag-type elements (L1). Both are impossible, so H = M. ∎

Examples of the shapes: 108: (Z₃² × Z₂²) ⋊ Z₃ with M = T of type α, D a Klein group acting on F (it does not occur: Theorem 11 of [`charparity.md`](charparity.md)). 72: M = Z₃ of Fano type with H/M ≅ S₄, or type α with H/M ≅ D₈. No real example is known.

## 4. {2, 5}-groups

**Lemma 4.1 (D₁₀).** If an involution t (centre C, axis ℓ) inverts an element τ of order 5, then C = c_τ, ℓ = l_τ, and τ is also an elation with centre C and axis ℓ.

*Proof.* t fixes c_τ and l_τ, so c_τ ∈ ℓ and C ∈ l_τ; if C ≠ c_τ then ℓ = l_τ = C c_τ. Put t′ = τtτ⁻¹ ≠ t; tt′ is a power of τ of order 5.
- C = c_τ: t′ has centre τ(C) = C. Elations with a common centre form a group, so τ is an elation with centre C. It fixes all lines through C, so t′ has axis τ(ℓ) = ℓ, tt′ is an elation with axis ℓ, and so is τ.
- C ≠ c_τ, ℓ = l_τ: t′ has axis τ(ℓ) = ℓ, so τ is an elation with axis ℓ, fixing ℓ pointwise. Then t′ has centre τ(C) = C, and tt′ has centre C, but τ has centre c_τ ≠ C. Contradiction. ∎

**Theorem 4.** Let H ≤ G be a {2, 5}-group with 5 | |H|. Then the Sylow 5-subgroup P is normal, H = P ⋊ S with S a 2-group, and |H| divides 400. H fixes a flag (for P ≅ Z₅: (c_τ, l_τ); Z₂₅: that of its subgroup of order 5; Z₅²: the flag of Proposition 2).

*Proof.* |P| ≤ 25 and |S| ≤ 16. The number of Sylow 5-subgroups divides 16 and is ≡ 1 (mod 5): 1 or 16. If 16, then N_H(P) = P, which is abelian, so by Burnside's normal complement theorem H = K ⋊ P with |K| = 16, K = O₂(H). P acts on K/Φ(K) ≅ F₂^d with d ≤ 3 (K is not Z₂⁴: at most 5 involutions); 5 ∤ |GL(3, 2)|, so P acts trivially on K/Φ(K), hence on K. Then P ⊴ H, a contradiction. So P ⊴ H. ∎

*Remark.* An element g of order 25: g⁵ is an elation with centre c and axis l, and g fixes only c and only l (on the 20 lines ≠ l through a point R ∈ l ∖ {c}, g⁵ fixes none, so ⟨g⟩ would have orbits of length 25 > 20).

*Order 400.* |H| = 400 does not occur (Theorem 12 of [`order400.md`](order400.md)): if 25 divides |H|, every involution of H is a (c, l)-elation and H is semiregular off l (Lemma 12.1 there); for |H| = 400 this gives a (20, 20, 20, 1) relative difference set in H, which an exhaustive computer search rules out (contradiction in every case).

*Order 200.* |H| = 200 does not occur either (Theorem 12.5 of [`order200.md`](order200.md)): then H has two regular point orbits off l, the Sylow 2-subgroup must be Z₄ × Z₂, and an exhaustive computer search for one line orbit gives a contradiction in every case. So a {2, 5}-subgroup has order dividing 400, different from 400 and 200, and at most 100.

*Order 80.* For the shape of a {2, 5}-group of order 80 see Proposition 16.3 of [`charparity2.md`](charparity2.md) (no contradiction is known).

## 5. Order 19, triangle type

**Proposition 5.** Suppose G has an element σ of order 19 of triangle type. Then **G = ⟨σ⟩ ≅ Z₁₉**.

*Proof.* This is Theorem 8 of [`order19_normalizer.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order19_normalizer.md): by Corollary 7 there, G ≅ Z₁₉ unless G contains a group of type D19, B, A1 or A7; D19 is excluded by Theorem D of [`d19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/d19.md), and B, A1, A7 by Theorem T3 of [`order3.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order3.md) (computer). ∎

A second proof through the group structure (it uses Theorem A; without the last step it gives |G| dividing 171). G is solvable, so C_G(F(G)) ≤ F(G).
- Let r ≠ 19 be a prime with O_r(G) ≠ 1, and R = O_r(G). σ normalises R, and C_R(σ) ≤ C_G(σ) ∩ R = ⟨σ⟩ ∩ R = 1 (Proposition 4 of [`order19_normalizer.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/order19_normalizer.md)). So σ acts fixed-point-freely on R, and steps 4–5 of the proof of Theorem 6 there give a contradiction (|E| ≡ 1 (mod 19) is too large for E = Ω₁(Z(R))).
- So F(G) = O₁₉(G) = ⟨σ⟩ (Sylow 19-subgroups have order 19), and ⟨σ⟩ ⊴ G. G/⟨σ⟩ embeds in Aut(Z₁₉) ≅ Z₁₈ (C_G(σ) = ⟨σ⟩).
- If |G/⟨σ⟩| is even, some 2-element g maps to the element of order 2 of Z₁₈; g² ∈ ⟨σ⟩ is a 2-element, so g is an involution inverting σ: type D19, excluded ([`d19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/d19.md)). So |G/⟨σ⟩| divides 9.
- An element of order 3 in G/⟨σ⟩ lifts to one of order 3 normalising ⟨σ⟩: type B, A1 or A7 of Proposition 5 there. Theorem T3 excludes these, so G = ⟨σ⟩.

## 6. Order 19, homology

**Proposition 6.** Suppose G has a homology ψ of order 19. Then |G| divides 760 or 1368.

*Proof.* By Theorem 19h of [`homology19.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19.md), H = ⟨ψ⟩ ⊴ G, |C_G(ψ)| divides 19 · 60 and G/C_G(ψ) embeds in Z₁₈. H is a central Sylow subgroup of C_G(ψ), so C_G(ψ) = H × K with |K| dividing 60. 15 ∤ |G| (Corollary 2″).
- 5 | |G|: then 3 ∤ |G|, |C_G(ψ)| divides 19 · 4 · 5, and the 2-part of G/C_G(ψ) is ≤ 2. |G| divides 760.
- 5 ∤ |G|: |K| divides 12. For a Sylow 3-subgroup S, |S ∩ K| ≤ 3 and S/(S ∩ K) is cyclic. If |S| = 27, S is 3^{1+2}_+ (exponent 3), which has no cyclic quotient of order 9. So |S| ≤ 9 and |G| divides 19 · 4 · 9 · 2 = 1368. ∎

**Corollary 6′.** In Proposition 6, if 5 ∤ |G|, then |G| divides 684 = 2² · 3² · 19 or 456 = 2³ · 3 · 19. So |G| ≤ 760 in the homology case. (Superseded by Proposition 6′.)

*Proof.* G is solvable (Theorem A), so it has a Hall {2, 3}-subgroup K, of order |G|/19, a divisor of 72. By Corollary 11.3 of [`charparity.md`](charparity.md) (already by Corollary 9.4 of [`parity.md`](parity.md)), |K| ≤ 48, and |K| > 36 only for groups of order 48, which does not divide 72. So |K| divides 36 or 24. ∎

This uses only results that were already in these notes before [`order200.md`](order200.md) and [`charparity2.md`](charparity2.md); the new results of those notes do not change the homology case (its {2, 5}-part divides 40).

**Proposition 6′.** Suppose G has a homology ψ of order 19. Then **G = ⟨ψ⟩ ≅ Z₁₉**.

*Proof.* Theorem H of [`homology19_group.md`](https://github.com/yudaikobayashi/projective-plane-order-20-collineation-19/blob/main/notes/homology19_group.md). In short: with H = ⟨ψ⟩ ⊴ G (Theorem 19h), Π has a polarity δ inverting ψ, G = H ⋊ C_G(δ), and by hand |G| divides 342 (no element of order 4 or 5 and no Klein four-group commutes with ψ, nothing inverts ψ); two computer searches show that G has no element of order 3 and that no involution commutes with ψ. ∎

## 7. Proof of Theorem B

G is solvable (Theorem A) and 15 ∤ |G| (Corollary 2″).
- 7 | |G|: Theorem 7 of [`order7.md`](order7.md) and §8 below.
- 19 | |G|: Sylow 19-subgroups have order 19, so all elements of order 19 are of the same type. Triangle type: Proposition 5. Homology: Proposition 6′. In both cases G ≅ Z₁₉.
- Otherwise G is a {2, 3, 5}-group with 15 ∤ |G|: a {2, 3}-group (Theorem 3 with its refinements, including Theorem 16.2 of [`charparity2.md`](charparity2.md)) or a {2, 5}-group (Theorem 4, Theorem 12 of [`order400.md`](order400.md), Theorem 12.5 of [`order200.md`](order200.md)). ∎

## 8. Order 7: no D₄₂ and no group of order 126 (Theorem D′)

**Theorem D′.** A projective plane of order 20 has no collineation group isomorphic to D₄₂ (the dihedral group of order 42). Consequently the group (Z₇ × Z₃) ⋊ Z₆ of order 126 does not occur either.

*Prior result.* This is Theorem B of Janko–van Trung 1980: their "Frobenius group of order 42" is ⟨ρ, α⟩ with ρ of order 21 and α an involution inverting ρ, that is, D₄₂ (a Frobenius group with kernel Z₂₁). Our proof was found independently. Janko–van Trung 1980, Theorem B, proves that the Frobenius group ⟨ρ, α⟩ of order 42 with ρ of order 21 and α an involution inverting ρ, i.e. D₄₂, does not occur; it does not concern F₄₂ = Z₇ ⋊ Z₆.

The proof is in the companion repository [projective-planes-dihedral-groups-hadamard-designs](https://github.com/yudaikobayashi/projective-planes-dihedral-groups-hadamard-designs) ([`notes/theorem.md`](https://github.com/yudaikobayashi/projective-planes-dihedral-groups-hadamard-designs/blob/main/notes/theorem.md), §5, the application to order 20). In short: Theorem 1 there shows (by hand, for every order n > 2) that a collineation group N of order n + 1 fixing an antiflag (P₀, L₀) and semiregular off P₀, inverted by an involution, makes the plane equivalent to an (n − 1) × (n − 1) array with entries 0 or pairs {±d} ⊂ N; for n = 20 and N = Z₂₁ an exhaustive search by two independent programs gives a contradiction in every case. The hypotheses hold for every D₄₂ = Z₂₁ ⋊ ⟨t⟩ in a plane of order 20 by Theorem 7 of [`order7.md`](order7.md): an element of order 7 and an element of order 3 commuting with it are of antiflag type with the same antiflag, so Z₂₁ is semiregular off P₀; t is an elation since 20 is not a square.

*Why the group of order 126 contains D₄₂.* In G = (Z₇ × Z₃) ⋊ Z₆ (Corollary 11.4 of [`charparity.md`](charparity.md)), C_G(τ) ≅ Z₂₁ is normal, and an involution t (the cube of a generator of Z₆) centralises no non-trivial element of Z₂₁ (such an element would fix the centre of the elation t, a point of L₀ ≠ P₀); a fixed-point-free automorphism of order 2 of an abelian group of odd order is inversion, so ⟨Z₂₁, t⟩ ≅ D₄₂.

**Confidence** (our own estimate after an independent re-derivation and re-computation; not peer reviewed): 94% for the order-20 statements, not counting Theorem 7 of [`order7.md`](order7.md) (90%).

**Corollary D′.** If 7 divides |Aut Π|, then Aut Π is Z₇, D₁₄, Z₂₁, F₂₁, F₄₂ or Z₃ × F₂₁ (order ≤ 63). (Later: Z₃ × F₂₁ does not occur either, Theorem Z of [`z3xf21.md`](z3xf21.md). So the list is Z₇, D₁₄, Z₂₁, F₂₁, F₄₂, of order ≤ 42. An earlier version added "with Janko–van Trung 1980 (no F₄₂), of order ≤ 21"; that was a misreading, see the note after Theorem D′. This is Corollary Z there. F₄₂ is excluded by Theorem F42 of [`f42.md`](f42.md), so the list is Z₇, D₁₄, Z₂₁, F₂₁, of order ≤ 21.)

*Proof.* By Theorem 7 of [`order7.md`](order7.md), ⟨τ⟩ ⊴ G, C = C_G(τ) is Z₇ or Z₂₁, G/C embeds in Aut(Z₇) ≅ Z₆, and the Sylow 3-subgroup is elementary abelian; G has no element of order 14 (item 4 of Theorem S of [`sylow.md`](sylow.md)).
- C = Z₇: G = Z₇ ⋊ Q with Q ≤ Z₆ acting faithfully: Z₇, D₁₄, F₂₁ or F₄₂.
- C = Z₂₁ = ⟨τ⟩ × A, A = ⟨a⟩ of antiflag type: |G/C| ∈ {1, 2, 3, 6}. |G/C| = 1: Z₂₁. |G/C| = 2: an involution t inverts τ, and it does not centralise a (L1 of §3), so it inverts a: G ≅ D₄₂, excluded by Theorem D′. |G/C| = 3: an element b of order 3 outside C acts on τ with order 3, and centralises a (⟨a, b⟩ lies in an elementary abelian Sylow 3-subgroup): G ≅ Z₃ × F₂₁. |G/C| = 6: G ≅ (Z₇ × Z₃) ⋊ Z₆ (Corollary 11.4 of [`charparity.md`](charparity.md)), excluded by Theorem D′. ∎
