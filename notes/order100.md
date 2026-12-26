# Order 100 with Sylow 2-subgroup Z₄ and an elation subgroup

**Proposition 100b.** Let H ≤ Aut Π have order 100 with Sylow 2-subgroup S = ⟨s⟩ ≅ Z₄, and suppose some subgroup U of order 5 of H consists of elations. Then there is a contradiction.

**Corollary.** Z₁₀₀, Dic₂₅, Z₅ × F₂₀ and Z₅² ⋊ Z₄ (s acting as diag(−1, 2)) do not occur. Z₅ × Z₂₀, Z₅² ⋊ Z₄ (s acting as −I) and Z₅ × Dic₅ occur at most without an elation subgroup of order 5.

With Proposition 100a of [`order4.md`](order4.md) and Theorem Z10 of [`z10.md`](z10.md), the groups of order 100 that remain are Z₅ × Z₂₀, Z₅² ⋊ Z₄ (s ↦ −I) and Z₅ × Dic₅, each with P ≅ Z₅² and no subgroup of order 5 consisting of elations. **The bound |Aut Π| ≤ 100 is unchanged here.** Theorem H100c of [`h100c.md`](h100c.md) has since removed the rest of order 100, so the bound is now 50.

*Second proof (Theorem E25).* Proposition 100b also follows from Theorem E25 of [`e25.md`](e25.md): U lies in the Sylow 5-subgroup of H, which has order 25, and no subgroup of order 25 contains a non-identity elation. That proof uses only the Sylow 5-subgroup (an array over P/U ≅ Z₅) and different programs. The same applies to Proposition 100a of [`order4.md`](order4.md).

| part | method |
|---|---|
| which groups (§1) | by hand |
| the model (§2) | by hand; checked on PG(2, 4) and PG(2, 8) |
| H̄ = Dic₅ (§3) | by hand; two programs |
| H̄ = Z₂₀ (§4) | computer, two independent programs with different models and splits |
| other proofs of Proposition 100b | Theorem H100c of [`h100c.md`](h100c.md) (three programs, another model); Theorem E25 of [`e25.md`](e25.md) |

## 1. Which groups

As in [`order4.md`](order4.md): H fixes a flag (c, l), its involutions are (c, l)-elations, it is semiregular off l (Corollary A2), and an element of order 4 fixes one point and one line (Theorem C1).
- If P ≅ Z₂₅, an element g of order 25 has g⁵ an elation (it acts on the 21 points of l with orbits of length 1 or 5). So U = ⟨g⁵⟩ exists: Z₁₀₀, Dic₂₅.
- Z₅ × F₂₀: s² inverts a subgroup of order 5, which then consists of elations (Lemma 4.1 of [`solvable.md`](solvable.md)). The same holds for Z₅² ⋊ Z₄ with s ↦ diag(−1, 2), where s² = diag(1, −1).
- Z₅ × Z₂₀, Z₅² ⋊ Z₄ (s ↦ −I), Z₅ × Dic₅: U may or may not exist.

In each case E_H = E(c, l) ∩ H = U⟨s²⟩ has order 10 (E(c, l) has order dividing 20 and no element of order 4, and a subgroup of order 20 of H contains an element of order 4). E_H and U are normal in H (U is the Sylow 5-subgroup of E_H), so E_H/U is a normal subgroup of order 2 of H̄ = H/U, hence central: H̄ has order 20, a cyclic Sylow 2-subgroup and the central involution z (the image of s²), Ω̄ = ⟨z⟩, so H̄ ≅ Z₂₀ or Dic₅ (not F₂₀). The quotient K = H̄/Ω̄ = H/E_H is Z₁₀ or D₁₀.

## 2. The model

**Orbits.** K acts freely on the 20 lines through c other than l. (In short: the stabiliser H_m of such a line contains E_H and is semiregular on the 20 points of m ∖ {c}, so |H_m| is 10 or 20; a subgroup of order 20 would contain an element of order 4 fixing m, against Theorem C1; so H_m = E_H.) In detail: an element of order 2 lifts to an element of order 4 (Theorem C6); an element of order 5 lifts to an element of order 5 outside U, which has a = 0 (its only fixed line is l), or to an element of order 25, which cannot fix a line m ≠ l through c (25 ∤ 20 on m ∖ {c}). So these lines form 2 orbits of length 10, each line with stabiliser E_H; dually for the 20 points of l ∖ {c}.

**Classes.** A point class is a U-orbit of points off l (5 points on one line through c); a line class is a U-orbit of lines not through c (5 lines through one point of l). There are 80 of each. A point class X̄ and a line class 𝓛 are either incident (every point of X̄ on exactly one line of 𝓛) or not. Each point class is incident with 20 line classes, exactly one through each point of l ∖ {c}. Two point classes on one line through c have no common line class; two others have 5. Dually for line classes.

**The array.** H̄ is semiregular on point classes and on line classes, with 4 orbits each. The 4 point classes on a line m through c form 2 Ω̄-orbits, lying in different H̄-orbits. Choose base classes x̄₁, x̄₂ on one line m₁, x̄₃, x̄₄ on a line m₂ of the other orbit, and line classes L̄₁, L̄₂ through a point R₁ ∈ l, L̄₃, L̄₄ through a point R₂ of the other orbit. Put T_ij = {h ∈ H̄ : h x̄ᵢ I L̄ⱼ}. Then:
- T₁ⱼ ⊔ T₂ⱼ and T₃ⱼ ⊔ T₄ⱼ are transversals of Ω̄ (10 elements); dually T_i1 ⊔ T_i2 and T_i3 ⊔ T_i4 are transversals of Ω̄.
- Rows: Σⱼ T_ij⁻¹T_ij = 20 + 5(H̄ − Ω̄); Σⱼ T_1j⁻¹T_2j = Σⱼ T_3j⁻¹T_4j = 5(H̄ − Ω̄); Σⱼ T_ij⁻¹T_i′j = 5H̄ for i ∈ {1, 2}, i′ ∈ {3, 4}.
- Columns: the same with Σᵢ T_ij T_ij′⁻¹.
- Each row has sizes 7, 6, 4, 3 in some order (Σⱼ |T_ij| = 20, Σⱼ |T_ij|² = 110).

**Two decompositions used by the two programs.**
- (A) The first program uses only the rows and the first kind of transversals. It puts F = T₁ + T₂, G = T₁ − T₂, F′ = T₃ + T₄, G′ = T₃ − T₄ (rows of 4 cells). The conditions become F⁻¹F = 40 + 20(H̄ − Ω̄), F⁻¹G = 0, G⁻¹G = 40, F⁻¹F′ = 20H̄, F⁻¹G′ = G⁻¹F′ = G⁻¹G′ = 0.
- (B) The second program uses all of the above. It splits ℚH̄ = ℚH̄(1 + z)/2 ⊕ ℚH̄(1 − z)/2.
  - In the image in ℚK, the structure forces t₁₂ = t₂₁ = K − t₁₁ and so on, and the array is determined by A = t₁₁, B = t₁₃, C = t₃₁, D = t₃₃. With α = K − 2A, β = K − 2B, γ = K − 2C, δ = K − 2D (±1 vectors on K): **α\*α + β\*β = 20, γ\*γ + δ\*δ = 20, α\*γ + β\*δ = 0.**
  - The (1 − z) part gives the lifts of each row (2²⁰ sign choices).

**Checks of the model.** The construction was carried out in PG(2, 4) (H = ⟨J⟩ ≅ Z₄, J a 3 × 3 Jordan block; n = 4, λ = 1) and in PG(2, 8) (a subgroup of order 16 of the unitriangular group UT(3, 8), U of order 2; n = 8, λ = 2), computing T_ij from the plane. The structure and all row and column equations hold (with 20, 5 replaced by n, λ).

## 3. H̄ = Dic₅

Then K = D₁₀, and there is no pair of ±1 vectors α, β on D₁₀ with α\*α + β\*β = 20. So (B) has no solution.

*Proof.* Write D₁₀ = ⟨r⟩ ⋊ ⟨f⟩, α = a + b f, β = c + d f with a, b, c, d ±1 vectors on Z₅ = ⟨r⟩. Since f x f = x̄ on ℤ⟨r⟩, α\*α = āa + b̄b + 2āb f. So the condition is

  āa + b̄b + c̄c + d̄d = 20,  āb + c̄d = 0  (in ℤZ₅).

- At the trivial character the sums a(1), …, d(1) are odd and their squares add up to 20, so they are {±3, ±3, ±1, ±1}. Since a(1)b(1) = −c(1)d(1), each of the pairs (a, b), (c, d) has one sum ±3 and one sum ±1.
- A ±1 vector of length 5 with sum ±3 has one entry of the other sign, so |x(ζ)|² = 4 at every character ζ ≠ 1. One with sum ±1 has two entries of the minority sign, so |x(ζ)|² = 4|1 + ζᵐ|² = 6 ± 2√5.
- At ζ ≠ 1, |a(ζ)|²|b(ζ)|² = |c(ζ)|²|d(ζ)|² gives 4y = 4y′, where y, y′ are the values of the two vectors with sum ±1. So y = y′, and the first equation gives 4 + y + 4 + y′ = 20, so y = 6. That contradicts y = 6 ± 2√5. ∎

Computer: the number of such pairs on D₁₀ is 0 in two programs (`rkg.cpp`, `d10.py`). The same count on Z₁₀ gives 6400 in both.

## 4. H̄ = Z₂₀

**Program 1 (decomposition (A), Python).** The rows F are listed up to symmetry: 52 classes of cells, **172 classes of rows F** (|Aut| = 8). For each F the program lists the signings G, the rows F′, and the rows G′ compatible with them, and checks the last equation. 8 classes have no signing G. In the other 164 classes there is no (F, G, F′, G′).

**Program 2 (decomposition (B), C++).** This program was written without reading Program 1, after deriving the model independently.
- On K there are 6400 pairs (A, B) and 128,000 quadruples (A, B, C, D), in **2 classes** under the symmetries.
- For each class, the lifts of each row are listed by meeting in the middle: 1536 lifts up to multiplying the row by z.
- Rows 1–2 and rows 3–4 have 144 compatible pairs each. **No row of the pair {1, 2} is compatible with a row of the pair {3, 4}**, so there is no solution.
- Checks:
  - `fftcheck.py` (NumPy, FFT, all 2²⁰ lifts, no meeting in the middle and no normalisation): 3072 lifts per row, 576 compatible pairs within each pair of rows, 0 between them.
  - 200 random quadruples of the 128,000, without the symmetry reduction: the same.
  - The lifts from meeting in the middle equal the lifts from a naive search.
- Program 2 also recounts the numbers of Program 1 from its own group tables: 52 cell classes, and 172 row classes (Z₂₀) and 509 (Dic₅).

**Controls of Program 2.**
- The same search finds 4 solutions for PG(2, 4) and 16 for PG(2, 8).
- Without the equations between the two pairs of rows, the counts above are not 0: 128,000 quadruples on K, 3072 lifts per row, 576 pairs within each pair of rows.

## 5. Status of the Dic₅ case in Program 1

Decomposition (A) does not use the column structure, so §3 does not apply to it directly. A run of Program 1 for Dic₅ (509 row classes) was started as a third check and was not carried to the end; it is not needed, since §3 is a proof by hand, confirmed by two programs, and Theorem H100c of [`h100c.md`](h100c.md) covers the same groups by another model.

## References

- [`order4.md`](order4.md) (Corollary A2, Theorem C, Proposition 100a), [`z10.md`](z10.md), [`solvable.md`](solvable.md) and the other notes of this repository.
