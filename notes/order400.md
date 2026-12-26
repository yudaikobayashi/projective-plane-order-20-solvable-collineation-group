# No collineation group of order 400

Π is a projective plane of order 20 and G = Aut Π. We use [`sylow.md`](sylow.md) and [`solvable.md`](solvable.md) (Theorem 4, Lemma 4.1, Proposition 2 and the Remark after Theorem 4); the notation is that of [`solvable.md`](solvable.md): an element τ of order 5 has all its fixed points on a line l_τ and all its fixed lines through a point c_τ ∈ l_τ. Involutions are elations (Baer; 20 is not a square). E(c, l) denotes the group of elations with centre c and axis l.

## Main results

**Lemma 12.1.** Let H ≤ G be a {2, 5}-group whose Sylow 5-subgroup P has order 25, and let (c, l) be the flag fixed by H (Theorem 4 of [`solvable.md`](solvable.md)). Then every involution of H is an elation with centre c and axis l, and H is semiregular on the 400 points off l and on the 400 lines not through c.

**Theorem 12.** Aut Π has no subgroup of order 400.

**Corollary 12.2.** A {2, 5}-subgroup of Aut Π has order dividing 400 and different from 400; in particular its order is at most 200. (Later: the order 200 is excluded as well, Theorem 12.5 of [`order200.md`](order200.md), so the order is at most 100; the resulting bounds for |Aut Π| are in Theorem B of [`solvable.md`](solvable.md).)

Kramer 1985 states, by computer, that a plane of order 20 has no homology of order 19. We do not use Kramer 1985. The homology case is treated in Proposition 6 and Corollary 6′ of [`solvable.md`](solvable.md).

**Method.** Lemma 12.1 and the reduction of Theorem 12 (§2, §3) are by hand. If |H| = 400, H is regular on the points off l, and Π gives a (20, 20, 20, 1) relative difference set in H relative to the stabiliser N of a line through c (the case (b) of Dembowski–Piper, with a non-abelian group allowed). Its image in H/P leaves only H/P ≅ Z₄ × Z₄ (computer, by two programs), and an exhaustive search over the 396 cases that remain, up to automorphisms, gives a **contradiction in every case** (computer, by two independent programs; §4).

**Relation to the literature.** For **abelian** groups, an (n, n, n, 1) relative difference set exists only if n is a prime power (Blokhuis–Jungnickel–Schmidt 2002); that excludes the abelian groups of order 400 here. We know that paper only by its title and statement and do not use it. The groups of order 400 that occur in Theorem 12 are mostly non-abelian. We did not find Theorem 12 in the literature we searched.

**Checks** (not peer reviewed). Lemma 12.1 and the reduction (§1, §2, Steps 4–9) were re-derived line by line in an audit on 2026-12-27; the computations were made by two independent programs (§4, §5). **A second proof of Theorem 12, without the searches of this note:** a group P ⋊ S of order 400 contains the subgroup P ⋊ S′ of order 100 for any S′ ≤ S of order 4, and there is no {2, 5}-subgroup of order 100 (Corollary of [`h100c.md`](h100c.md), which uses Lemma 12.1 of this note but not Theorem 12). Also, by Theorem C5 of [`order4.md`](order4.md) (by hand), S is Z₄ × Z₄ or Z₄ ⋊ Z₄, in agreement with Proposition 12.3.

## 1. Lemma 12.1

*Proof.* By Theorem 4 of [`solvable.md`](solvable.md), P ⊴ H and H fixes a flag (c, l): for P ≅ Z₅², the flag of Proposition 2; for P ≅ Z₂₅ = ⟨g⟩, the flag (c, l) of τ = g⁵, which is an elation with centre c and axis l (Remark after Theorem 4). In both cases **c is the only point and l the only line fixed by P**, and **P is semiregular off l and on the lines not through c** (Proposition 2; for Z₂₅, every non-identity element has a power that is a non-identity (c, l)-elation, and such an elation fixes only the points of l and the lines through c).

Let t ∈ H be an involution, with centre C and axis ℓ.
- *t does not commute with P.* Then t inverts an element τ of order 5 of P: for P ≅ Z₂₅ the only involution of Aut(Z₂₅) ≅ Z₂₀ is inversion, so t inverts g and g⁵; for P ≅ Z₅², t acts as an involution of GL(2, 5), which has an eigenvalue −1. By Lemma 4.1 of [`solvable.md`](solvable.md), C = c_τ and ℓ = l_τ. For P ≅ Z₅², c_τ = c and l_τ = l by Proposition 2; for P ≅ Z₂₅, τ is a power of g⁵ (it has order 5), so again (c_τ, l_τ) = (c, l).
- *t commutes with P.* Then P fixes C and ℓ, so C = c and ℓ = l.

So every involution of H is a (c, l)-elation, and fixes no point off l and no line not through c.

Let x be a point off l. H_x ∩ P = 1, since P is semiregular off l. As P ⊴ H, H_x embeds in H/P, so H_x is a 2-group. A non-identity 2-group contains an involution, which would fix x. So H_x = 1. Dually for a line not through c. ∎

*Remarks.*
- The involutions of a Sylow 2-subgroup S of H lie in S ∩ E(c, l), which is semiregular on the 20 points ≠ c of a line through c other than l; so |S ∩ E(c, l)| ≤ 4, and S has at most 3 involutions (this is also Corollary 9.1 of [`parity.md`](parity.md)). The involutions of H need not lie in one Sylow 2-subgroup: if an involution t inverts a (c, l)-elation τ ∈ P (allowed by Lemma 4.1), the conjugates τᵏtτ⁻ᵏ are 5 distinct involutions.
- For |H| = 400 we get |S| = 16, and Lemma 12.1 contains the last statement of Theorem 14 of [`sylow.md`](sylow.md) for S (all involutions of S share centre and axis, and S is semiregular off ℓ), now for the whole group H.

## 2. Reduction to a relative difference set

Let H ≤ G have order 400. Then H = P ⋊ S with |P| = 25 and |S| = 16 (Theorem 4 of [`solvable.md`](solvable.md)), and Lemma 12.1 applies.

**Step 1 (orbits).** H is semiregular on the 400 points off l and on the 400 lines not through c, so it is **regular** on both. Let m ≠ l be a line through c. The stabiliser H_m is semiregular on the 20 points of m ∖ {c} (they are off l), so |H_m| ≤ 20 and the orbit of m has at least 400/20 = 20 elements. So H is transitive on the 20 lines ≠ l through c, and **N = H_m has order 20 and is regular on m ∖ {c}**.

**Step 2 (the equation).** Fix a point x₀ ∈ m ∖ {c} and a line L₀ not through c, and put
D = {h ∈ H : h x₀ ∈ L₀}.
L₀ has 20 points off l and H is regular off l, so |D| = 20. In the group ring Z[H]:

**D⁻¹D = 20 + H − N.**

*Proof.* The coefficient of h in D⁻¹D is #{d ∈ D : dh ∈ D} = #{d ∈ H : x₀ ∈ d⁻¹L₀ and h x₀ ∈ d⁻¹L₀}. As d runs over H, d⁻¹L₀ runs over the 400 lines not through c, each once. So the coefficient is the number of lines not through c that contain both x₀ and h x₀:
- h = 1: the lines through x₀ other than x₀c: 20.
- h ∉ N: h x₀ ≠ x₀, and the line x₀(h x₀) does not pass through c (otherwise it is m = x₀c and h x₀ ∈ m, so h m = m and h ∈ N): 1.
- h ∈ N ∖ {1}: x₀ ≠ h x₀ both lie on m, which passes through c: 0. ∎

N need not be normal. Equivalently, D is a set of representatives of the left cosets hN, and the quotients d⁻¹d′ (d ≠ d′ ∈ D) are distinct and cover H ∖ N. That is, D is a (20, 20, 20, 1) relative difference set in H relative to N (with N not necessarily normal). The set of solutions is invariant under D ↦ hD (h ∈ H).

**Step 3 (the image in S).** Let π : Z[H] → Z[S] be induced by H → H/P ≅ S, and E = π(D) = Σ_s E(s) s with E(s) = |D ∩ Ps| ≥ 0. N ∩ P = U has order 5 (|N| = 20, and P ⊴ H), and the Sylow 2-subgroup W_N of N maps isomorphically onto W = NP/P, of order 4. Then

**E⁻¹E = 20 + 25 S − 5 W**, with Σ_s E(s) = 20 and Σ_s E(s)² = 40.

**Step 4 (W ≤ Φ(S)).** Let χ : S → {±1} be a homomorphism. Applying χ: χ(E)² = 20 − 5 Σ_{w ∈ W} χ(w). If χ is non-trivial on W, then Σ_W χ = 0 and χ(E)² = 20, which is not the square of an integer. So W lies in the kernel of every such χ, i.e. **W ≤ Φ(S)**.

In particular W is normal in S: for S abelian trivially; for S non-abelian with at most 3 involutions (the possible S are listed in §3), |Φ(S)| ≤ 4, so W = Φ(S); and if |Φ(S)| = 2 (S ≅ Z₂ × Q₈) there is no W at all.

**Step 5 (S/W).** Let F be the image of E in S/W (order 4). Then F⁻¹F = 20 + 100 (S/W) − 20 = 100 (S/W), so Σ F(x) = 20 and Σ F(x)² = 100 with 4 entries; by Cauchy–Schwarz, **F = (5, 5, 5, 5)**: E has sum 5 on each coset of W.

## 3. The Sylow 2-subgroup: only Z₄ × Z₄

The groups of order 16 with at most 3 involutions (Remark in §1) are Z₁₆, Z₄ × Z₄, Z₈ × Z₂, Z₄ ⋊ Z₄, M₁₆, Q₁₆ and Z₂ × Q₈.

**Proposition 12.3 (computer).** The equation E⁻¹E = 20 + 25 S − 5 W of Step 3 has non-negative integer solutions only for **S ≅ Z₄ × Z₄ and W = Ω₁(S)** (the elements of order ≤ 2, ≅ Z₂²): there are 2048 solutions, 128 up to translation. For the other six groups there is a contradiction in every case.

Two computations ([`code/order400/`](../code/order400/)):
- `rds400.py`: for each normal subgroup W of order 4 (Step 4 allows only normal W, and excludes Z₂ × Q₈), all distributions of sum 5 on the 4 cosets of W (Step 5), 56⁴ per W, checked against the autocorrelation. Z₄ × Z₄ with W = Ω₁: 2048; all other (S, W): 0. `rds400c.py` repeats the Z₄ × Z₄ case and stores the 128 classes up to translation (`Elist.txt`).
- `independent/eenum.c` (written separately): for each of the 7 groups, **all** 36,466,264 non-negative integer vectors on S with sum 20 and sum of squares 40, keeping those whose autocorrelation is 40 at 1 and 20 or 25 elsewhere, with the value 20 exactly on a subgroup W of order 4. It assumes neither W ≤ Φ(S), nor W normal, nor Step 5. Result: Z₄ × Z₄ 2048 (all with W = Ω₁), the other six 0. The 128 classes agree with `Elist.txt`.

So **S ≅ Z₄ × Z₄**, and Ω = Ω₁(S) ≅ Z₂² consists of 1 and the three involutions of S, all (c, l)-elations (Lemma 12.1).

## 4. The groups and the search

**Step 6 (the groups).** S ≅ Z₄ × Z₄ acts on P through φ : S → Aut P.
- P ≅ Z₂₅: φ(S) lies in the elements of order dividing 4 of Aut(Z₂₅) ≅ Z₂₀, the group ⟨7⟩ (7² ≡ −1 mod 25).
- P ≅ Z₅²: φ(S) is an abelian subgroup of GL(2, 5) of exponent dividing 4. As x⁴ − 1 splits into distinct linear factors over F₅, φ(S) is simultaneously diagonalisable: φ(s) = diag(2^{λ₁(s)}, 2^{λ₂(s)}) with λ₁, λ₂ : S → Z/4.

**Step 7 (N).** W_N is a Klein four-group contained in some Sylow 2-subgroup of H. All Sylow 2-subgroups are conjugate to S under P, and replacing x₀ by p x₀ (p ∈ P) replaces N by pNp⁻¹. So we may assume W_N ≤ S; since W_N maps onto W = Ω₁(S) (§3) and S ∩ P = 1, **W_N = Ω**. Then **N = U Ω** with U = N ∩ P of order 5, normalised by Ω. (If Ω acts trivially on P, Ω is normal in H and is the Sylow 2-subgroup of every N; otherwise this holds after the conjugation above.)

**Step 8 (normalisation).** Left multiplication D ↦ hD preserves the equation and replaces E by π(h)E. So E may be taken among the 128 translation classes of §3, with the representative chosen so that E(1) > 0; then left multiplication by an element of P (which does not change E) puts 1 ∈ D.

**Step 9 (symmetry).** A pair (A, α), α ∈ Aut S ≅ GL(2, Z/4) and A ∈ Aut P with φ ∘ α = A φ A⁻¹ on S, gives an automorphism (p, s) ↦ (A p, α s) of H. It maps N = UΩ to (AU)Ω and E to E ∘ α⁻¹. Up to these maps (and swapping the two coordinates of Z₅²) there are

**22 pairs (H, N)** (3 with P ≅ Z₂₅, 19 with P ≅ Z₅²) **and 396 triples (H, N, E).**

**Step 10 (search).** For each of the 396 triples, a depth-first search for D: 1 ∈ D, one element from each left coset of N, the quotients d⁻¹d′ all distinct and outside N, and |D ∩ Ps| = E(s) for every s.

**Result: there is a contradiction in every case: no D exists for any of the 396 triples.** This proves Theorem 12. ∎

| program | cases | nodes in total | largest case | time |
|---|---|---|---|---|
| `rds400d.py` + `rdsdfs.cpp` | 396 (22 pairs) | 907,487,295 | 46,688,996 | about 2 hours, one core |
| `independent/runall.py` + `rdsrev.c` | 396 (22 pairs) | 298,872,575 | 15,199,588 | about 25 minutes, 14 cores |

The two programs search different trees, so their node counts differ. Their numbers of E per pair (H, N) agree as multisets (2, 2, 4 ×6, 8 ×2, 16 ×8, 32 ×3, 128).

When an element of Ω inverts all of P (for example λ = (0, 1) for Z₂₅, or λ₁ = λ₂ = (0, 1) for Z₅²), the search ends after at most a few hundred nodes. For Z₅² this agrees with the hand argument: by Lemma 4.1 every subgroup of order 5 would then consist of (c, l)-elations, so Σ a_j = 24 in Proposition 2 of [`solvable.md`](solvable.md), not 4.

## 5. Independent re-computation and controls

**Independent re-computation** ([`code/order400/independent/`](../code/order400/independent/)), written without using the first programs:
- `grp16.py` builds the 7 groups of order 16 as monomial matrices and checks their invariants (element orders, commutativity, |Φ|).
- `eenum.c`: the enumeration of §3, without Steps 4 and 5.
- `cases.py` does **not** assume diagonalisation: for P ≅ Z₅² it lists all 3616 commuting pairs (A, B) in GL(2, 5) with A⁴ = B⁴ = I, and divides by GL(2, Z/4) × GL(2, 5) (11 orbits, covering all 3616). Result: 22 pairs (H, N) and 396 triples, as in Step 9.
- `rdsrev.c` is a different search tree: the elements of each P-coset are chosen in increasing order up to the quota E(s), the differences are kept as a bit set, and the normalisation puts a fixed lift of some s₀ with E(s₀) > 0 in D. All 396 triples: no D (table above).

**Controls.** No plane of order 20 is known, so the controls use the planes PG(2, q) and abelian groups with known answers.
- Type (b) groups of PG(2, q): G_f = {(x, y) ↦ (x + f(d) y + b, y + d)}, f an additive bijection of GF(q), fixing the flag ((1 : 0 : 0), z = 0); it is regular off the line and on the lines not through the point, and non-abelian for suitable f; N = {d = 0}. `ctl_rds.py` (rdsdfs): q = 4, 5, 7, 8, 9, 16, abelian and non-abelian, solutions in every case (e.g. q = 4: 16 and 32, q = 8: 4096 and 1024). For q even and f = 0 (the translation group, not regular on lines) there are none, as expected. `independent/ctl.py` (rdsrev): q = 4, 5, 7, 8, the same counts, and every D found is checked directly.
- The quotient constraint loses nothing: for q = 4, 5, 7, 8 the number of solutions of the search constrained by an image E in a quotient equals the number of unconstrained solutions with that image, for every E (`independent/ctl.py`, quotient by a central subgroup in N; `independent/ctl2.py`, also by subgroups not in N).
- Abelian groups (`rdsgen.py`, `rdsgen.log`): Z₅² relative to Z₅: 20 solutions with 1 ∈ D (the sets {(x, ax² + bx)}), Z₇²: 42, Z₄ × Z₄ relative to Ω₁: 16, Z₄³: 4096, Z₃⁴ relative to Z₃²: 11664; Z₂⁴, Z₆², Z₁₀²: 0.

## 6. What is not checked

- The list of groups of order 16 with at most 3 involutions is taken from the standard classification of groups of order 16 (`grp16.py` only checks that the 7 groups built are pairwise non-isomorphic and have ≤ 3 involutions).
- The symmetry reduction of Step 9 and the case list were made twice (`rds400d.py`, `independent/cases.py`), the second without diagonalisation; both give 22 and 396.
- The bound in the homology case is not affected by this note.

## References

- A. Blokhuis, D. Jungnickel, B. Schmidt, Proof of the prime power conjecture for projective planes of order n with abelian collineation groups of order n², Proc. Amer. Math. Soc. 130 (2002). (Title and statement only; not used.)
- P. Dembowski, F. Piper, Quasiregular collineation groups of finite projective planes, Math. Z. 99 (1967) 53–75.
- E. Kramer, On projective planes of order 20, Rad. Mat. 1 (1985) 173–177 (zbMATH 0588.51007). (Not used.)
