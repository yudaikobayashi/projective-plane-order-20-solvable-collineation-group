# Parity of the number of orbits, and no D₈

Π is a projective plane of order n (from §2 on, n = 20) and G a group of collineations. We use [`sylow.md`](sylow.md), [`order7.md`](order7.md) and [`solvable.md`](solvable.md).

## Main results

**Lemma P (orbit matrices).** If G has k point orbits of lengths w_i and k line orbits of lengths u_j, then n^{k−1} · ∏ w_i · ∏ u_j is a square.
**Corollary P1.** If a prime r divides n to an odd power and r ∤ |G|, then the number k of point orbits is odd.

**Theorem 9.** A projective plane of order n ≡ 4 (mod 8), n not a square, has no collineation group isomorphic to D₈ (dihedral of order 8). In particular a plane of order 20 has none.

**Corollaries (n = 20).**
- 9.1: in a 2-subgroup of Aut Π, all involutions share their axis or all share their centre, and there are **at most 3** of them.
- 9.2: for an element ρ of order 3 of Fano type, the Sylow 2-subgroups of N(⟨ρ⟩) have order ≤ 4.
- 9.3: Aut Π has no subgroup S₄.
- 9.4: a {2, 3}-subgroup of Aut Π has order ≤ 36, or is one of two groups of order 48 or one group of order 108 (§4). The group of order 108 is removed in [`charparity.md`](charparity.md) (Theorem 11, no Z₃ × Z₂²), so the order is ≤ 48; 2O is removed in [`charparity2.md`](charparity2.md) (Theorem 16.2), so order 48 only for (Z₄ × Z₄) ⋊ Z₃.

**Relation to the literature.** Lemma P is known: it is Dembowski 1958, Satz 9(d) (p. 81), stated for tactical decompositions, Block 1967, Corollary 5.2 (p. 43), for designs, and Lander 1983, Theorem 3.21 (p. 98), for an arbitrary automorphism group of a symmetric design (all read). Two companions there: for standard and semi-standard groups n is a square or the number of orbits is odd (Theorem 3.22, p. 98), and if a prime p divides n to an odd power and divides no orbit length, there is a square condition modulo p on the product of the orbit lengths (Theorem 3.23, p. 99). Corollary P1 is close to the consequence Dembowski draws on p. 82 (if the decomposition is symmetric and the number of classes is even, n is a square). The orbit-matrix identity A U Aᵀ = nW + wwᵀ behind it is standard (Hughes 1957; Lander 1983). We did not find Theorem 9 for general n in the literature we searched. For n = 12 it is contained in the result of Janko and Tran van Trung (1982) that a plane of order 12 has no four-group (Theorem A there, read; proved with a computer).

**Method.** By hand, derived independently more than once (not peer reviewed); the computations below are controls only. Corollary 9.4 also depends on Theorem 9 of [`sylow.md`](sylow.md) (shape of Syl₃) and Theorem 14 there.

## 1. Lemma P

Let O_1, …, O_k be the point orbits (lengths w_i) and L_1, …, L_{k′} the line orbits (lengths u_j). Put a_{ij} = number of points of O_i on a line of L_j, b_{ji} = number of lines of L_j through a point of O_i, so w_i b_{ji} = u_j a_{ij}. Write A = (a_{ij}), W = diag(w), U = diag(u), v = n² + n + 1.

*Proof.*
- Fix P ∈ O_i and count pairs (line m through P, point Q ∈ O_k on m): one line for Q ≠ P, n + 1 for Q = P. So Σ_j a_{kj} b_{ji} = w_k + n δ_{ik}, i.e. AB = nI + w1ᵀ.
- With B = U Aᵀ W⁻¹: **A U Aᵀ = nW + wwᵀ.**
- nW + wwᵀ is positive definite of rank k, so k′ ≥ k; dually k′ = k.
- det(nW + wwᵀ) = n^k ∏w · (1 + Σ w_i/n) = n^{k−1} ∏w · (n + v) = n^{k−1} (n + 1)² ∏w. The left side is det(A)² ∏u. So **n^{k−1} ∏w ∏u is a square.** ∎
- Over Q also U ⊕ ⟨nv⟩ ≅ nW ⊕ ⟨v⟩ (the vector 1 is orthogonal to the hyperplane Σ w_i x_i = 0 for both W and nW + wwᵀ, with values v and v(n + 1)²). Not used below.

*Proof of P1.* The w_i, u_j divide |G|, so they are prime to r, and the r-adic valuation of n^{k−1}∏w∏u is (k − 1) v_r(n). It is even, and v_r(n) is odd, so k is odd. ∎

- By Burnside, k|G| = Σ_{g ∈ G} fix(g). So, for n = 20 and 5 ∤ |G|: **Σ_g fix(g) ≡ |G| (mod 2|G|)**.
- P1 says nothing when |G| is odd (pairing g with g⁻¹ already gives k ≡ v ≡ 1 mod 2). It matters for groups of even order.
- If r | |G|, the same argument gives (k − 1) v_r(n) + Σ v_r(w_i) + Σ v_r(u_j) ≡ 0 (mod 2).
- Small consequences for n = 20 (Burnside mod 2|G|): an element of order 4 has f₄ ≡ 1 (mod 4) fixed points (G = Z₄: 4k = 421 + 21 + 2f₄ with k odd). For G = Z₈ = ⟨g⟩, with f₄ = fix(g²) and f₈ = fix(g): 8k = 421 + 21 + 2f₄ + 4f₈ with k odd, that is, **f₄ + 2f₈ ≡ 7 (mod 8)**. Lemma P alone does not give f₈ mod 4; by Lemma 16.1 of [`charparity2.md`](charparity2.md) (elementary, and independent of this note) an element of order 8 fixes only the centre C of its involution, so f₈ = 1 and **f₄ ≡ 5 (mod 8)**. Elements of prime order give nothing. (Not used elsewhere.)

## 2. Theorem 9

*Proof.* Let D₈ = ⟨s, t⟩ ≤ Aut Π, z = s².
- Since n is not a square and even, involutions are elations (Baer): exactly n + 1 fixed points, on the axis. Let z have centre C and axis ℓ.
- Commuting elations share their axis or their centre (Lemma 17 of [`order7.md`](order7.md)). So each non-central involution has axis ℓ or centre C. t and tz have the same type, and so have ts and ts³ (elations with a common axis or centre form a group).
- If t and ts both have axis ℓ, then D₈ is a group of elations with axis ℓ. Elations with axis ℓ and different centres commute, so the non-abelian D₈ lies in E(P, ℓ) for one centre P, which is semiregular on the n points ≠ P of a line through P other than ℓ: 8 | n. But n ≡ 4 (mod 8). Dually if both have centre C. If t has both axis ℓ and centre C, the same contradiction arises whatever the type of ts.
- So (up to duality) t has axis ℓ and centre ≠ C, and ts has centre C and axis m ≠ ℓ. Then s = t · ts acts on ℓ as ts does (t fixes ℓ pointwise), and its only fixed point on ℓ is ℓ ∩ m = C. Since Fix(s) ⊆ Fix(z) = ℓ, **fix(s) = fix(s³) = 1**.
- Burnside: k = (v + 5(n + 1) + 2 · 1)/8 = (n + 2)(n + 4)/8. For n = 8m + 4 this is (8m + 6)(m + 1), **even**. (n = 20: 528/8 = 66.)
- n/4 is odd and not a square, so an odd prime r divides n to an odd power, and r ∤ 8. By P1, k is odd. Contradiction. ∎

Orders covered: n = 12, 20, 28, 44, 52, 60, 68, 76, … (36 is a square).

*Controls (computer).* In PG(2, 4), PG(2, 8), PG(2, 16) every D₈ found has exactly the shape of the proof: involutions are elations, types mixed, fix(s) = 1, k = (n + 2)(n + 4)/8 = **6, 15, 45**. For n = 4 (k = 6 even) n is a square, so P1 does not apply; for n = 8, 16, 8 | n. In PG(2, 3), (2, 5), (2, 7) (involutions are homologies) k = 5, 9, 13 is odd, as P1 requires. Lemma P (the matrix identity, the square condition, the rational equivalence) and P1 held for all subgroups tested in PG(2, q), q = 3, 4, 5, 7, 8, 9, 16 (2-groups, D₈'s and groups of even order). No plane of order n ≡ 4 (mod 8), non-square, is known, so no example satisfies the hypothesis of Theorem 9 itself.

## 3. Corollaries for n = 20

**9.1.** Let S be a 2-subgroup of Aut Π.
- Two involutions of different types (axis ℓ, centre ≠ C; centre C, axis ≠ ℓ) do not commute (Lemma 17), so they generate a dihedral 2-group containing D₈. So all involutions have a common axis, or all a common centre.
- **At most 3 involutions.** Say all have axis ℓ, and let E = S ∩ E(ℓ). |E| ≤ 16, so at most 15 points of ℓ are centres of elements of E; take P ∈ ℓ that is not. If an element of E fixes a line m ≠ ℓ through P, m passes through its centre Q ≠ P, so m = PQ = ℓ. So E is semiregular on the 20 lines ≠ ℓ through P, and |E| ≤ 4. All involutions lie in E. Dually for a common centre.
- So S is one of Z₂, Z₄, Z₂², Z₈, Z₄ × Z₂, Q₈, Z₁₆, Z₈ × Z₂, Z₄ × Z₄, Z₄ ⋊ Z₄, M₁₆, Q₁₆, Z₂ × Q₈.

**9.2.** For ρ of Fano type, N(⟨ρ⟩) acts on F = Fix(ρ) with kernel a 3-group, so its Sylow 2-subgroups embed in that of PGL(3, 2), which is D₈. D₈ itself is excluded, so the order is ≤ 4 (and Q₈ does not normalise ⟨ρ⟩).

**9.3.** S₄ has Sylow 2-subgroup D₈.

## 4. {2, 3}-subgroups (Corollary 9.4)

This refines Theorem 3 of [`solvable.md`](solvable.md), with the same notation: H ≤ Aut Π a {2, 3}-group, M = O₃(H), D = O₂(H).

| M | H |
|---|---|
| 1 | a 2-group (list 9.1), A₄, SL(2, 3), **2O** (binary octahedral, 48; excluded later, Theorem 16.2 of [`charparity2.md`](charparity2.md)), **(Z₄ × Z₄) ⋊ Z₃** (48) |
| Z₃, antiflag type | Z₃, S₃ |
| Z₃, Fano type | H/M is 1, Z₂, Z₄, Z₂² or A₄; \|H\| ≤ 36 |
| Z₉ | Z₉ × D or Z₉ ⋊ Z₄ with \|D\| ≤ 4; \|H\| ≤ 36 |
| Z₃², type α | \|H\| ≤ 36 (e.g. T × D, T ⋊ Z₄), or **(Z₃² × Z₂²) ⋊ Z₃** (108) |
| Z₃², type β / γ; 3^{1+2}_+ | order 9 / ≤ 18 / 27 |

So **|H| ≤ 36, or H is one of two groups of order 48 or one group of order 108.** Orders 54 and 72 do not occur. (Corollary 11.3 of [`charparity.md`](charparity.md) removes the group of order 108 and shortens several rows: |H| ≤ 48. Theorem 16.2 of [`charparity2.md`](charparity2.md) removes 2O.)

*Proof (changes to Theorem 3 of solvable.md).*
- **M = 1.** H/D is 1, Z₃ or S₃.
  - H/D = Z₃: D has an automorphism of order 3 and is in list 9.1: Z₂² (H = A₄), Q₈ (SL(2, 3)), Z₄ × Z₄, or Z₂ × Q₈. In Z₂ × Q₈, Φ(D) is characteristic, so Z₃ fixes its 3 involutions, and Z(D) ≅ Z₂² is central in H: a Klein group commuting with a Fano-type element of order 3 (L1 of solvable.md). Each of its involutions preserves F = Fix(ρ) and acts on it as an elation of F whose centre and axis are its own (proof of Lemma 18 of order7.md). If the three shared centre and axis, two of them would act alike on F (PG(2, 2) has one elation with given centre and axis), and their product, an involution, would fix F pointwise; but an elation's fixed points are collinear. So they do not share both. But a Sylow 2-subgroup of order 16 has all its involutions in E(C, ℓ) (Theorem 14 of sylow.md). Contradiction.
  - H/D = S₃: |D| ≤ 8, and D is Z₂² (then H ≅ S₄, Corollary 9.3) or Q₈. For Q₈, H/Z(Q₈) ≅ S₄ and H is GL(2, 3) (Sylow 2-subgroup SD₁₆ ⊇ D₈, excluded) or 2O (Sylow 2-subgroup Q₁₆).
- **M = Z₃, Fano type.** The kernel of H → PGL(3, 2) is M, and the Sylow 2-subgroup has order ≤ 4 (9.2). Of the {2, 3}-subgroups of PGL(3, 2) with that 2-part, Z₃ and S₃ would make O₃(H) larger than M. So H/M ∈ {1, Z₂, Z₄, Z₂², A₄}.
- **M = Z₉.** The Sylow 3-subgroup is M (a Sylow 3-subgroup of order 27 is 3^{1+2}_+, of exponent 3). A Sylow 2-subgroup normalises ⟨u³⟩ (Fano type), so has order ≤ 4 (9.2). An involution cannot invert u (it would invert u³, Lemma 18 of order7.md). So H = Z₉ × D or Z₉ ⋊ Z₄.
- **Z₃², type α.** The kernel on F is M; the image is a 2-group, now of order ≤ 4 (proper subgroup of D₈), or A₄. So |H| ≤ 36 or |H| = 108.
- The other rows are as in solvable.md. ∎

Not yet excluded at this point, and no contradiction found from P1 or the local conditions: Z₆, S₃, A₄, Z₃ ⋊ Z₄, Z₁₂, Z₁₈, Z₃₆, SL(2, 3), 2O, (Z₄ × Z₄) ⋊ Z₃, and groups of order 16. (The group of order 108 is excluded by Lemma Q\* in [`charparity.md`](charparity.md), which also lists what the character parities leave. Later, [`charparity2.md`](charparity2.md) excludes 2O (Theorem 16.2) and Z₈ × Z₂, M₁₆, Z₂ × Q₈ (Proposition 14.1); the others remain.)

## References

- D. R. Hughes, Collineations and generalized incidence matrices, Trans. Amer. Math. Soc. 86 (1957) 284–296.
- P. Dembowski, Verallgemeinerungen von Transitivitätsklassen endlicher projektiver Ebenen, Math. Z. 69 (1958) 59–89.
- R. E. Block, On the orbits of collineation groups, Math. Z. 96 (1967) 33–49.
- E. S. Lander, Symmetric Designs: An Algebraic Approach, Cambridge University Press, 1983 (read in part: pp. 95–99 and 102–103 of Chapter 3).
- Z. Janko, Tran van Trung, Projective planes of order 12 do not have a four group as a collineation group, J. Combin. Theory Ser. A 32 (1982) 401–404 (read).
- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
