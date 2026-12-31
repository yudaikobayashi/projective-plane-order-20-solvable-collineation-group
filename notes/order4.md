# Collineations of order 4; no element of order 8, no Q₈, no {2, 5}-subgroup of order 80

Π is a projective plane of order 20 (in Lemma B, of order n ≡ 4 mod 8) and G = Aut Π. We use [`solvable.md`](solvable.md) (Theorem 4, Lemma 4.1, Proposition 2), [`parity.md`](parity.md) (Lemma P, Corollary P1, Corollary 9.1), [`order400.md`](order400.md) (Lemma 12.1) and [`charparity2.md`](charparity2.md) (Proposition 14.1, Proposition 16.3). Notation as there: involutions are elations (Baer; 20 is not a square); E(C, ℓ) is the group of elations with centre C and axis ℓ; an element τ of order 5 fixes 1 + 5a_τ points, all on a line l_τ, and 1 + 5a_τ lines, all through a point c_τ ∈ l_τ (0 ≤ a_τ ≤ 4, a_τ = 4 for an elation). (FP) is Baer's theorem: a collineation fixes as many points as lines.

## Main results

**Lemma A.** If an involution t (centre C, axis ℓ) commutes with an element τ of order 5, then C = c_τ and ℓ = l_τ.

**Corollary A2.** Let H ≤ G be a {2, 5}-group with 5 | |H|. Then H fixes a flag (c, l), every involution of H is a (c, l)-elation, and H is semiregular on the 400 points off l and on the 400 lines not through c. (Lemma 12.1 of [`order400.md`](order400.md) proved this when 25 | |H|.)

**Lemma B (n ≡ 4 mod 8).** Let Π be a projective plane of order n ≡ 4 (mod 8) and u a collineation of order 4 such that t = u² is an elation with centre C and axis ℓ. Then u fixes at most two points of ℓ ∖ {C}.

**Theorem C (n = 20).**
1. A collineation u of order 4 fixes exactly one point (the centre C of u²) and exactly one line (the axis ℓ of u²).
2. There is no elation of order 4. E(C, ℓ) is 1, Z₂, Z₂², Z₅, Z₁₀, D₁₀, Z₂ × Z₁₀ or D₂₀.
3. **There is no collineation of order 8.**
4. **There is no subgroup Q₈**; hence no SL(2, 3) and no Q₁₆.
5. A Sylow 2-subgroup of G is 1, Z₂, Z₄, Z₂², Z₄ × Z₂, Z₄ × Z₄ or Z₄ ⋊ Z₄.
6. If a 2-subgroup S contains an element of order 4, all its involutions have the same centre C and the same axis ℓ, Ω = Ω₁(S) ≤ E(C, ℓ), and S/Ω is semiregular on ℓ ∖ {C} and on the lines ≠ ℓ through C.

*Note (2026-12-28) on Theorem C2.* D₂₀ (the dihedral group of order 20) is excluded by Theorem D20 of [`d20.md`](d20.md) (by hand + computer, two independent programs): there is no (D₂₀, 20, 1)-difference matrix with 20 rows, so E(C, ℓ) ≇ D₂₀, and G has no subgroup isomorphic to D₂₀ at all. So E(C, ℓ) is 1, Z₂, Z₂², Z₅, Z₁₀, D₁₀ or Z₂ × Z₁₀. Theorem D20 is not used in this note (the group Q ≅ D₂₀ of §6 is a quotient of H, not a subgroup of G).

*Note (2026-12-31) on Theorem C2.* Z₂ × Z₁₀ is excluded as E(C, ℓ) by Theorem Z2Z10 of [`z2xz10.md`](z2xz10.md) (by hand + computer, one complete run): there is no (Z₂ × Z₁₀, 20, 1)-difference matrix with 20 rows. So E(C, ℓ) is 1, Z₂, Z₂², Z₅, Z₁₀ or D₁₀, and no plane of order 20 is (C, ℓ)-transitive. Theorem Z2Z10 is not used in this note.

**Theorem 80.** G has no {2, 5}-subgroup of order 80. Hence a {2, 5}-subgroup whose order is divisible by 5 has order 5, 10, 20, 25, 40, 50 or 100 (with Corollary 12.6 of [`order200.md`](order200.md)); the 2-subgroups are those of Theorem C5, of order at most 16.

**Proposition 100a.** Let H ≤ G have order 100 with Sylow 2-subgroup Z₂², and suppose some subgroup of order 5 of H consists of elations. Then there is a contradiction. In particular Z₂ × Z₅₀ and Z₅ × D₂₀ do not occur, and in Z₁₀ × Z₁₀ no subgroup of order 5 consists of elations.

**Method.** Lemma A, Lemma B and Theorem C are by hand. Theorem 80 splits by Proposition 16.3 of [`charparity2.md`](charparity2.md) into a_τ = 4 and a_τ = 0; in each case the hand part reduces H to an array of subsets of a group of order 16 or 20 with equations in the group ring, and the computer shows that the array cannot be completed (for S = Z₄ ⋊ Z₄, a_τ = 4, also by hand). Proposition 100a is the same method for order 100.

**Relation to the literature.** Lemma B is of the type of the known results on autotopisms of Latin squares (the three permutations of an autotopism cannot all have all cycle lengths divisible by the 2-part of n); here it is proved directly. We did not find Theorem C, Theorem 80 or Proposition 100a in the literature we searched.

**How each result is obtained** (not peer reviewed; the hand proofs were re-derived line by line in an audit on 2026-12-27):

| result | method |
|---|---|
| Lemma A, Corollary A2 | by hand |
| Lemma B | by hand; controls PG(2, 4), PG(2, 16) |
| Theorem C1–C4, C6 | by hand (uses Corollary P1 of [`parity.md`](parity.md); C6 uses only C1 and the list of C5) |
| Theorem C5 | by hand (uses Corollary 9.1 of [`parity.md`](parity.md) and Proposition 14.1 of [`charparity2.md`](charparity2.md)) |
| Theorem 80, a_τ = 4 | Z₄ ⋊ Z₄ by hand and computer; Z₄ × Z₄ by computer (three programs) |
| Theorem 80, a_τ = 0 | computer (D₂₀: three implementations; Z₂ × Z₁₀: two) |
| Proposition 100a | computer (three programs); a second proof by Theorem E25 of [`e25.md`](e25.md) |

Theorem 80 also follows from Theorem 40 of [`order40.md`](order40.md) (a group ⟨τ⟩ ⋊ S of order 80 contains ⟨τ⟩ ⋊ S′ of order 40), which uses other models.

## 1. Lemma A and its corollaries

*Proof of Lemma A.* τ fixes C and ℓ (it commutes with t), so C ∈ Fix(τ) ⊂ l_τ, and ℓ, a fixed line of τ, passes through c_τ. The element g = τt has order 10, and Fix(g) = Fix(τ) ∩ Fix(t) for points and for lines. The points fixed by t are those of ℓ, the lines fixed by t are those through C.
- ℓ = l_τ, C ≠ c_τ: g fixes the 1 + 5a_τ points of Fix(τ) ⊂ ℓ, and one line (the only line through c_τ and C is l_τ). By (FP), a_τ = 0; then τ fixes only the point c_τ, but it fixes C ≠ c_τ.
- C = c_τ, ℓ ≠ l_τ: g fixes the points of Fix(τ) ∩ ℓ ⊂ l_τ ∩ ℓ = {c_τ}, one point, and all 1 + 5a_τ lines fixed by τ (they pass through c_τ = C). So a_τ = 0; but ℓ ≠ l_τ is a second fixed line of τ, so a_τ ≥ 1.
- C ≠ c_τ, ℓ ≠ l_τ: C and c_τ lie on both l_τ and ℓ, so ℓ = l_τ. ∎

**Corollary A1.** An involution normalising ⟨τ⟩ is a (c_τ, l_τ)-elation (Lemma A if it centralises τ, Lemma 4.1 of [`solvable.md`](solvable.md) if it inverts it).

*Proof of Corollary A2.* If |P| = 25 this is Lemma 12.1 of [`order400.md`](order400.md). If |P| = 5, P = ⟨τ⟩ is normal in H (Theorem 4 of [`solvable.md`](solvable.md)), so every involution normalises ⟨τ⟩ and is a (c, l)-elation, (c, l) = (c_τ, l_τ), by A1. The stabiliser of a point off l meets P trivially (Fix(τ) ⊂ l), so it is a 2-group without involutions, i.e. trivial. Dually for lines. ∎

**Corollary A3.** No involution inverts an element g of order 25. *Proof.* τ = g⁵ is a (c, l)-elation (g has orbits of length 1 or 5 on the 21 points of l, so τ fixes l pointwise). An inverting involution t is a (c, l)-elation (A1), and so is g t g⁻¹; their product t · g t g⁻¹ = g⁻² has order 25 and lies in E(c, l), whose order divides 20. ∎

## 2. Lemma B

*Proof.* Suppose u fixes three distinct points R₁, R₂, R₃ of ℓ ∖ {C}. Write ⟨u⟩ ≅ Z₄ additively. u commutes with t, so it fixes C and ℓ.
- ⟨u⟩ is semiregular on the n lines ≠ ℓ through R_k: if u^j ≠ 1 fixes such a line, so does t = u² (a power of u^j), but the lines fixed by t pass through C, and the only one through R_k is ℓ. So these lines form r = n/4 regular orbits; **r is odd** since n ≡ 4 (mod 8). Choose a base line B_k^α in each orbit (α = 1, …, r).
- ⟨u⟩ is semiregular on the n² points off ℓ (a non-trivial element fixing such a point has t as a power, and t fixes only the points of ℓ). For a point x off ℓ, the line xR_k is g_k B_k^{α_k} for unique α_k and g_k ∈ Z₄. Replacing x by u^h x adds h to every g_k, so α_k and b = g₂ − g₁, c = g₃ − g₁ ∈ Z₄ are invariants of the orbit of x. There are n²/4 = 4r² point orbits off ℓ.
- Fix (α, β). The 16 pairs of lines (g₁B₁^α, g₂B₂^β) meet in 16 distinct points off ℓ (two lines through different points of ℓ, neither equal to ℓ), and these are exactly the points with (α₁, α₂) = (α, β). For each value of g₂ − g₁ there are 4 pairs, forming one orbit. So among the orbits with (α₁, α₂) = (α, β), b takes each value of Z₄ once, and summing over all r² pairs (α, β):
  Σ b = r²(0 + 1 + 2 + 3) = 6r² ≡ 2 (mod 4) (r odd), the sum over all 4r² orbits.
- In the same way (pairs (R₁, R₃) and (R₂, R₃)): Σ c ≡ 2 and Σ (c − b) ≡ 2 (mod 4), since c − b = g₃ − g₂.
- But Σ (c − b) = Σ c − Σ b ≡ 0 (mod 4). Contradiction. ∎

*Controls* ([`code/order4/ctl_lemmab.py`](../code/order4/ctl_lemmab.py)). The bound 2 is attained: in PG(2, 4) (r = 1) an element of PΓL(3, 4) of order 4 with Frobenius part, whose square is an elation, fixes C and two further points of the axis (an enumeration of PΓL(3, 4) during the re-check; that program is not included). For r even the configuration exists: in PG(2, 16), u = A ∘ (x ↦ x⁴) with A = [[1, 0, α], [0, 1, 0], [0, 0, 1]], Tr_{F₁₆/F₄}(α) = 1, has order 4, u² is an elation, and u fixes C and four further points of the axis; the counts of the proof hold there with Σ b ≡ Σ c ≡ Σ(c − b) ≡ 0.

## 3. Theorem C

*Proof.*
1. Fix(u) ⊂ Fix(u²) = ℓ, and u fixes C. Let f be the number of fixed points of u. ⟨u⟩ is semiregular off ℓ (100 orbits) and acts on ℓ as an involution (t fixes ℓ pointwise), so the number of point orbits is 100 + f + (21 − f)/2 = (221 + f)/2. By Corollary P1 of [`parity.md`](parity.md) (5 ∤ 4) it is odd, so f ≡ 1 (mod 4). By Lemma B, f ≤ 3. So f = 1. The statement for lines follows by (FP) (the axis ℓ is fixed).
2. An elation of order 4 fixes the 21 points of its axis, against 1. E(C, ℓ) is semiregular on the 20 points ≠ C of a line ≠ ℓ through C, so its order divides 20, and it has no element of order 4; the groups of order dividing 20 without elements of order 4 are those listed.
3. Let g have order 8 and t = g⁴ (centre C, axis ℓ). g² has order 4 with square t, so by 1 it fixes no point of ℓ ∖ {C}. The group ⟨g⟩/⟨t⟩ ≅ Z₄ acts on ℓ ∖ {C}; every non-trivial subgroup contains the image of g², so the action is semiregular: 5 orbits. Off ℓ, ⟨g⟩ is semiregular: 50 orbits. With {C}: 56 point orbits, an even number, against P1 (5 ∤ 8).
4. In Q₈ the involution z (centre C, axis ℓ) is the square of all six elements of order 4, which by 1 fix no point of ℓ ∖ {C}. So Q₈/⟨z⟩ ≅ Z₂² is semiregular on ℓ ∖ {C}: 5 orbits; 50 orbits off ℓ; {C}. Again 56 orbits, against P1. SL(2, 3) and Q₁₆ contain Q₈.
5. By Corollary 9.1 of [`parity.md`](parity.md) and Proposition 14.1 of [`charparity2.md`](charparity2.md) a 2-subgroup is one of Z₂, Z₄, Z₂², Z₈, Z₄ × Z₂, Q₈, Z₁₆, Z₄ × Z₄, Z₄ ⋊ Z₄, Q₁₆; 3 and 4 remove Z₈, Z₁₆, Q₈, Q₁₆. (Z₄ ⋊ Z₄ = ⟨x, y | yxy⁻¹ = x⁻¹⟩ has Φ = ⟨x², y²⟩, and its three maximal subgroups ⟨x, y²⟩, ⟨x², y⟩, ⟨xy, x²⟩ are all Z₄ × Z₂; so it contains no Z₈ and no Q₈.)
6. In each group of the list containing an element of order 4 (Z₄, Z₄ × Z₂, Z₄ × Z₄, Z₄ ⋊ Z₄) the involutions lie in Ω = Ω₁(S) (of order 2 or 4), which is central, and every element outside Ω has order 4. Let u ∈ S have order 4 and t = u² (centre C, axis ℓ). An involution t′ of S commutes with u (Ω is central), so u fixes the centre C′ and the axis ℓ′ of t′; by 1, C′ = C and ℓ′ = ℓ. An element of S ∖ Ω has order 4, so by 1 it fixes no point of ℓ ∖ {C} and no line ≠ ℓ through C; Ω fixes all of them. ∎

*Remarks.* With f₄ = 1 the orbit counts of the remaining small groups are odd, as P1 requires: Z₁₂ and Z₃ ⋊ Z₄ 39, Z₃₆, Z₉ ⋊ Z₄, Z₃² × Z₄, Z₃² ⋊ Z₄ 15, Z₄ × Z₂ 61, Z₄ × Z₄ and Z₄ ⋊ Z₄ 31; for Z₁₂ and Z₃₆ the character parities of Lemma Q\* hold as well. So Theorem C removes no further {2, 3}-group by these counts.

## 4. {2, 5}-groups: consequences of Theorem C

Let H = P ⋊ S be a {2, 5}-group with 5 | |H|, fixing the flag (c, l) (Corollary A2).
- If S contains an element of order 4, S/Ω is semiregular on l ∖ {c} (C6). If |P| = 5, S/Ω also preserves the set of the 5a_τ fixed points ≠ c of τ on l and the 4 − a_τ orbits of length 5 of τ on l ∖ {c}; an element of order 4 that preserved a τ-orbit of length 5 would act on it with a fixed point (a permutation of 5 points of order ≤ 2, since its square is in Ω). So S/Ω is semiregular on both sets: **a_τ is even if |S/Ω| = 2, and a_τ ∈ {0, 4} if |S/Ω| = 4.** (This gives another proof of Proposition 16.3 of [`charparity2.md`](charparity2.md).) More generally, an element of order 4 normalising a subgroup U of order 5 forces a_U to be even. If |P| = 5 and S ≠ 1, then a_τ ≠ 3 (Theorem N1 and Corollary 2 of [`n1.md`](n1.md): an involution centralising τ is impossible, one inverting τ makes a_τ = 4).
- Order 80. |S| = 16, so S = Z₄ × Z₄ or Z₄ ⋊ Z₄ (C5), Ω ≅ Z₂², S/Ω ≅ Z₂², and a_τ ∈ {0, 4}.
- Order 40. S has order 8, so S = Z₄ × Z₂ (C3–C5).

## 5. Order 80 with a_τ = 4

Let |H| = 80, H = ⟨τ⟩ ⋊ S, τ a (c, l)-elation, N = ⟨τ⟩. Then E(c, l) ∩ H = NΩ has order 20 and Π is (c, l)-transitive.
- H is semiregular off l and on the lines not through c (A2). The N-orbits of points (80) and of lines not through c (80) are permuted semiregularly by S = H/N, 5 orbits each. A point N-orbit lies on one line through c; a line N-orbit consists of 5 lines through one point of l. A point class P̄ and a line class L̄ are either incident (each point of P̄ on exactly one line of L̄) or not.
- S/Ω is semiregular on the 20 lines ≠ l through c (C6), so a point H-orbit consists of all 80 points of 4 lines through c, and the point classes on one line through c are the 4 classes Ω x̄.
- Choose base classes x̄_i of points and L̄_j of lines (i, j = 1, …, 5), and let T_ij = {s ∈ S : s x̄_i I L̄_j}. Then **T_ij is a transversal of Ω in S** (4 elements, one in each coset), and in Z[S]
  Σ_j T_ij⁻¹ T_i′j = 5S (i ≠ i′),  Σ_j T_ij⁻¹ T_ij = 20 · 1 + 5(S − Ω).
  (The coefficient of s counts line classes through two point classes: two point classes on different lines through c have 5 common line classes, on the same line 0.) The action of S on τ does not appear, so one computation per group S covers all actions.
- **S = Z₄ ⋊ Z₄: no row exists (by hand).** With S = ⟨x, y⟩ as above, Ω = ⟨x², y²⟩, a transversal is T = {w₁, x w_x, y w_y, xy w_xy} (w ∈ Ω); put π = w₁w_xw_yw_xy. The part of T⁻¹T in the coset xΩ is x·{α, x²α, β, x²β} with α = w₁w_x, β = w_yw_xy, αβ = π; in yΩ it is y·{α′, y²α′, β′, y²β′} with α′ = w₁w_y, β′ = w_xw_xy; in xyΩ it is xy·{α″, y²α″, x²β″, x²y²β″} with α″ = w₁w_xy, β″ = w_xw_y (using (xy)² = y², x⁻¹y = x²·xy, y⁻¹x = x²y²·xy). The row condition (each element of S ∖ Ω exactly 5 times in the five cells) gives: in xΩ the number of cells with π ∈ {1, x²} is even; in yΩ the number with π ∈ {1, y²} is even; in xyΩ the number with π ∈ {x², x²y²} is even. The last two sets partition Ω, so the 5 cells would be an even number. Contradiction. (For Z₄ × Z₄ the degenerate set in xyΩ is {x², y²} and the count goes through.) The computer agrees: of the 256⁵ ordered 5-tuples of transversals, none satisfies the row condition.
- **S = Z₄ × Z₄: at most 3 rows (computer).** 256 transversals; the rows (row condition) fall into 23 classes under Aut(S) and translations. For each class of row 1, all rows compatible with it were listed (meet in the middle over the 256⁵ tuples; 0 to 43088 of them); the largest set of mutually compatible rows has 3 elements (5 are needed).

So **τ is not an elation**.

## 6. Order 80 with a_τ = 0

Now τ fixes only c and l. E(c, l) ∩ H has order dividing 20, contains Ω and no elation of order 5, so it is Ω, and Ω ⊴ H. Q = H/Ω has order 20 with Sylow 2-subgroup S/Ω ≅ Z₂², so **Q ≅ Z₂ × Z₁₀ or D₂₀**. Q is **regular** on l ∖ {c}: the stabiliser of a point has no element of order 5 (a_τ = 0) and its 2-part is trivial (C6), so it is trivial; dually on the lines ≠ l through c.
- Quotient by Ω: point classes Ω x (x off l; 100, on the lines through c, 5 per line) and line classes Ω L (L not through c; 100). Q acts semiregularly on both (5 orbits each). Take base points x₁, …, x₅ on one line m₀ through c, base lines L₁, …, L₅ through one point R₀ ∈ l ∖ {c}, and D_ij = {q ∈ Q : q x̄_i I L̄_j}.
- Each point class is incident with exactly one of L̄₁, …, L̄₅ (its 4 points join R₀ by the 4 lines of one class; the 5 classes through R₀ lie in the 5 different line orbits, as Q is regular on l ∖ {c}). So **each row {D_i1, …, D_i5} is a partition of Q**, and
  Σ_j D_ij⁻¹ D_ij = 20 + 4(Q − 1) = 16 + 4Q,  Σ_j D_ij⁻¹ D_i′j = 4(Q − 1) (i ≠ i′)
  (two point classes on different lines through c are joined by 16 lines, i.e. 4 line classes; on the same line, by none). In particular D_ij ∩ D_i′j = ∅.
- Sizes: Σ_j |D_ij| = 20, Σ_j |D_ij|² = 96, so each row has block sizes (6, 6, 4, 2, 2), (7, 5, 3, 3, 2) or (6, 5, 5, 3, 1).
- **Computer.** All rows were listed: **D₂₀: 1600 rows** (3 orbits under x ↦ b φ(x) a, a, b ∈ Q, φ ∈ Aut Q; all of type (6, 6, 4, 2, 2)); **Z₂ × Z₁₀: 214080 rows** (450 orbits; all three types occur). For a representative row 1 of each orbit, every row and every bijection of the blocks was tested against Σ_j D_1j⁻¹ D_2j = 4(Q − 1): **no two rows are compatible**, for both groups (5 rows are needed).

So **a_τ = 0 is impossible too, and Theorem 80 follows** (Proposition 16.3 of [`charparity2.md`](charparity2.md) or §4 leaves only a_τ ∈ {0, 4}). ∎

## 7. Order 100 with Sylow 2-subgroup Z₂² and an elation subgroup (Proposition 100a)

Let |H| = 100, S = Ω ≅ Z₂² (all (c, l)-elations), and U ≤ P of order 5 consisting of (c, l)-elations. Then E_H = E(c, l) ∩ H = UΩ has order 20 (it is regular on the 20 points ≠ c of each line ≠ l through c), U ⊴ H, and Π is (c, l)-transitive.
- H/E_H ≅ Z₅ acts freely on the 20 lines ≠ l through c: the stabiliser H_m of such a line m contains E_H and is semiregular on the 20 points of m ∖ {c} (Corollary A2), so H_m = E_H. (Alternatively: if P ≅ Z₅², Σ_j a_j = 4 (Proposition 2 of [`solvable.md`](solvable.md)) forces type (4, 0, 0, 0, 0, 0), so the other elements of order 5 fix only the line l through c; if P ≅ Z₂₅, an element g of order 25 fixing a line m ≠ l through c would have orbits of length 1 or 5 on m ∖ {c}, so g⁵, an elation, would fix a point off l.)
- H̄ = H/U ≅ Z₂ × Z₁₀. Indeed H̄ = (P/U) ⋊ Ω̄ has order 20 with Sylow 2-subgroup Z₂², so it is Z₂ × Z₁₀ or D₂₀, and it is D₂₀ only if an involution t ∈ Ω inverts P/U. If P ≅ Z₂₅, t would invert P, against Corollary A3. If P ≅ Z₅², t would invert a subgroup U′ ≠ U of order 5 (an eigenvector for −1 outside U, or all of P), and U′ would consist of elations (Lemma 4.1 of [`solvable.md`](solvable.md)), against Σ_j a_j = 4.
- With H̄ = H/U ≅ Z₂ × Z₁₀ and Ω̄ the image of Ω, the argument of §5 gives a 4 × 4 array of transversals T_ij of Ω̄ in H̄ (5 elements, 1024 possibilities) with
  Σ_j T_ij⁻¹ T_i′j = 5H̄ (i ≠ i′),  Σ_j T_ij⁻¹ T_ij = 20 + 5(H̄ − Ω̄).
- **Computer.** 52 classes of transversals, 20 classes of row 1 (under Aut and translations); each row 1 has 40 to 1920 compatible rows, but **no two rows compatible with row 1 are compatible with each other**: at most 2 mutually compatible rows (4 are needed).
- Which groups: in Z₂ × Z₅₀ the subgroup of order 5 consists of elations (it is the fifth power of an element of order 25, as in A3); in Z₅ × D₂₀ the Z₅ inverted by an involution consists of elations (Lemma 4.1 of [`solvable.md`](solvable.md)); in Z₁₀ × Z₁₀ the case is type (4, 0, 0, 0, 0, 0). ∎

## 8. What remains for order 100

The groups of order 100 not yet excluded (from Theorem 4, Lemma 4.1 and Proposition 2 of [`solvable.md`](solvable.md), Theorem C, Corollary A3 and Proposition 100a): with S ≅ Z₂², **Z₁₀ × Z₁₀** without an elation subgroup (since removed: Theorem Z10 of [`z10.md`](z10.md)); with S ≅ Z₄, **Z₁₀₀, Dic₂₅, Z₅ × Z₂₀, Z₅ × Dic₅, Z₅ × F₂₀, Z₅² ⋊ Z₄** (s acting as −I, or as diag(−1, 2)). For Z₅ × Z₂₀ and Z₅² ⋊ Z₄ with s ↦ −I the type of P is (4, 0, 0, 0, 0, 0) or (2, 2, 0, 0, 0, 0) (§4). An extension of the method of §7 to S ≅ Z₄ with an elation subgroup (Z₁₀₀, Dic₂₅, Z₅ × F₂₀, Z₅² ⋊ Z₄ with diag(−1, 2), and some cases of the others) is Proposition 100b of [`order100.md`](order100.md). **The bound |Aut Π| ≤ 100 is unchanged here** (Theorem H100c of [`h100c.md`](h100c.md) has since removed all groups of order 100 with S ≅ Z₄, so the bound is now 50); the {2, 5}-groups of order 80 are gone, as are Z₈, Q₈, SL(2, 3), Z₁₆, Q₁₆, D₅₀ and the faithful Z₂₅ ⋊ Z₄.

*Groups of order 100 with Sylow 2-subgroup Z₂².* Let H = P ⋊ S have order 100 with S ≅ Z₂² (Theorem 4 of [`solvable.md`](solvable.md)). If P ≅ Z₂₅, an involution acts on P trivially or by inversion (Aut Z₂₅ is cyclic), and inversion is excluded by Corollary A3; so H ≅ Z₂ × Z₅₀, and its subgroup of order 5 consists of elations. If P ≅ Z₅², every involution of S acts on P as a diagonalisable matrix with eigenvalues ±1, and a subgroup of order 5 inverted by an involution consists of (c, l)-elations, so it has a = 4 (Lemma 4.1 of [`solvable.md`](solvable.md)). By Proposition 2 of [`solvable.md`](solvable.md) (Σ a_j = 4), at most one of the six subgroups of order 5 is inverted by some involution of S. So no involution acts as −I, and S does not act faithfully (a Klein four-group in GL(2, 5) is conjugate to {diag(±1, ±1)}, which contains −I). Hence S acts trivially (H ≅ Z₁₀ × Z₁₀) or through one reflection (H ≅ Z₁₀ × D₁₀ = Z₅ × D₂₀, and the inverted subgroup consists of elations). So the six groups of order 100 with S ≅ Z₂² are treated as follows: Z₂ × D₅₀ by Corollary A3; Z₂ × (Z₅² ⋊ Z₂) (inversion) and D₁₀ × D₁₀ by Lemma 4.1 and Proposition 2; Z₂ × Z₅₀ and Z₁₀ × D₁₀ by Proposition 100a; Z₁₀ × Z₁₀ by Proposition 100a (type (4, 0, 0, 0, 0, 0)) and Theorem Z10 (the other types).

## 9. Computations

Programs and logs: [`code/order4/`](../code/order4/) (see its README), with the independent re-computations in [`code/order4/independent/`](../code/order4/independent/).

| claim | program | independent re-computation |
|---|---|---|
| §5, Z₄ ⋊ Z₄: no row | `row80.py` (0 row classes) | `independent/gen_rows.py`: exact count of valid rows among 256⁵ tuples: 0 (for Z₄ × Z₄: 33,034,338,304) |
| §5, Z₄ × Z₄: at most 3 rows | `row80.py`, `row80_check.py` | `independent/gen_rows.py` + `rowsearch.cpp`: same numbers of compatible rows (0 to 43088), max 3, with two different splits |
| §6, D₂₀ | `rows_a0.cpp`, `a0search.py`, `a0check.py` | `independent/c6e_d20.cpp` + `c6_closure.py` (block-by-block enumeration: 1600 rows, 3 orbits), `c6f_d20.cpp`, `c6_pairs.py` (0 compatible pairs); `pairq20.cpp` |
| §6, Z₂ × Z₁₀ | `rows_a0.cpp`, `a0search.py` | `independent/pairq20.cpp` (own enumeration, own symmetry reduction, own pair test) |
| §7 | `row100.py` | `independent/gen_rows.py` + `rowsearch.cpp`: 52 classes, 20 row-1 classes, compatible rows 40 to 1920, max 2 |

**Audit re-computation (2026-12-27)**, [`code/order4/audit/tarr.py`](../code/order4/audit/tarr.py) (Python with NumPy), written from §5 and §7 without using the programs above. It uses only the left translation of a column and the permutation of the columns for row 1, lists all rows compatible with a row 1 by meeting in the middle with an exact re-check, and tests the compatibility of two such rows by characters.
- §5, Z₄ ⋊ Z₄: 256 transversals in 16 classes under left translation; no multiset of 5 classes satisfies the row condition (0 rows).
- §5, Z₄ × Z₄: 412 multisets of cell classes satisfy the row condition, that is 33,034,338,304 ordered 5-tuples of transversals (the number of `independent/gen_rows.py`), in 23 classes under Aut(S). For a representative row 1 of each class, the rows compatible with it number 0 (16 classes), 20,096, 23,360, 31,872, 34,368, 42,112, 42,720 and 43,088; the largest set of mutually compatible rows has 3 elements (5 are needed).
- §7, Z₂ × Z₁₀: 372 multisets of cell classes satisfy the row condition, in 20 classes under Aut(H̄); the rows compatible with a row 1 number 40 to 1920; no two rows compatible with the same row 1 are compatible with each other (at most 2 mutually compatible rows; 4 are needed).

## References

- R. Baer, Projectivities with fixed points on every line of the plane, Bull. Amer. Math. Soc. 52 (1946) 273–286.
- the other notes of this repository, as cited.
