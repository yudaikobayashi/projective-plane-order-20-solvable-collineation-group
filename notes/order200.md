# No collineation group of order 200

Π is a projective plane of order 20 and G = Aut Π. We use [`solvable.md`](solvable.md) (Theorem 4, Lemma 4.1, Proposition 2 and the Remark after Theorem 4), [`parity.md`](parity.md) (Lemma P) and [`order400.md`](order400.md) (Lemma 12.1); the notation is that of [`solvable.md`](solvable.md): an element τ of order 5 has all its fixed points on a line l_τ and all its fixed lines through a point c_τ ∈ l_τ, and fixes 1 + 5a_τ points. Involutions are elations (Baer; 20 is not a square). E(c, l) denotes the group of elations with centre c and axis l.

## Main results

**Theorem 12.5.** Aut Π has no {2, 5}-subgroup of order 200.

**Corollary 12.6.** A {2, 5}-subgroup of Aut Π has order dividing 400 and different from 400 and 200; in particular its order is at most 100.

*Proof.* By Theorem 4 of [`solvable.md`](solvable.md) the order divides 400 = 2⁴ · 5²; Theorem 12 of [`order400.md`](order400.md) removes 400 and Theorem 12.5 removes 200. The next divisor is 100. ∎

The consequences for |Aut Π| are in Theorem B of [`solvable.md`](solvable.md) and in the [README](../README.md).

**Method.** By hand (§1, §2): if |H| = 200, then H = P ⋊ S with |P| = 25, |S| = 8, H has two regular orbits on the points off l, and a choice of base points and base lines gives four subsets D_ij of H (i, j = 1, 2) with four equations in Z[H]. By computer (§3): the images of the equations in Z[S] have solutions only for S ≅ Z₄ × Z₂. By computer (§4): for S ≅ Z₄ × Z₂, an exhaustive search for one line orbit (D₁₁, D₂₁), over all 28 group cases and 361 inputs up to symmetry, gives a **contradiction in every case**. Both computations were repeated by an independent program (§5).

**Relation to the literature.** For |H| = 400 the configuration is a (20, 20, 20, 1) relative difference set ([`order400.md`](order400.md)); for |H| = 200 it is a pair of such "half" sets, with two point orbits. We did not find Theorem 12.5 in the literature we searched.

**Checks** (not peer reviewed). The hand part (§1, §2, and the reductions of §3, §4) was re-derived line by line in an audit on 2026-12-27; the computations were made by two independent programs (§4, §5). **A second proof of Theorem 12.5, without the searches of this note:** a group P ⋊ S of order 200 contains the subgroup P ⋊ S′ of order 100 for any S′ ≤ S of order 4, and there is no {2, 5}-subgroup of order 100 (Corollary of [`h100c.md`](h100c.md), which does not use this note). Also, Z₈ and Q₈ are excluded by hand (Theorem C3 and C4 of [`order4.md`](order4.md)), in agreement with Proposition 12.7.

## 1. Setting and orbits

Let H ≤ G be a {2, 5}-group of order 200. By Theorem 4 of [`solvable.md`](solvable.md), the Sylow 5-subgroup P (order 25) is normal, H = P ⋊ S with |S| = 8, and H fixes a flag (c, l). By Lemma 12.1 of [`order400.md`](order400.md), **every involution of H is an elation with centre c and axis l**, and H is semiregular on the 400 points off l and on the 400 lines not through c. Recall also (Lemma 12.1 and its proof): c is the only point and l the only line fixed by P, and P has orbits of length 5 on l ∖ {c} and on the lines ≠ l through c (it fixes none of these 20 points and 20 lines, and 25 > 20).

**S.** A Sylow 2-subgroup has at most 3 involutions (Remark in §1 of [`order400.md`](order400.md); Corollary 9.1 of [`parity.md`](parity.md)). Of the groups of order 8, Z₂³ (7 involutions) and D₈ (5) are excluded, so **S ∈ {Z₈, Q₈, Z₄ × Z₂}**.

**Points off l.** H is semiregular there, so there are m = 400/200 = 2 orbits O₁, O₂, both regular; dually two regular orbits of lines not through c.

**Lines through c.** Let m₀ ≠ l be a line through c. Its stabiliser H_{m₀} is semiregular on the 20 points of m₀ ∖ {c} (they are off l), so |H_{m₀}| divides 20 and the orbit of m₀ has length 10 or 20.

*The parity of the number of orbits.* Let a be the number of H-orbits on l ∖ {c} and a′ the number of H-orbits on the lines ≠ l through c. Then **m ≡ a′ (mod 2)** (and dually m ≡ a).

*Proof.* Lemma P of [`parity.md`](parity.md), counted with 5-adic valuations: (k − 1) v₅(20) + Σ_i v₅(w_i) + Σ_j v₅(u_j) is even (the remark after the proof of P1). The point orbits are {c} (v₅ = 0), a orbits on l ∖ {c} (v₅ = 1: P has orbits of length 5 there, so the stabiliser of a point of l ∖ {c} meets P in a group of order 5), and m orbits off l (v₅ = 2, since H is semiregular there); so k = 1 + a + m. The line orbits are {l}, a′ orbits through c (v₅ = 1) and m orbits not through c (v₅ = 2); the number of line orbits is also k, so a = a′. The sum is (a + m) + a + 2m + a′ + 2m ≡ m + a′ (mod 2). ∎

With m = 2, a′ is even, so **the 20 lines ≠ l through c form two orbits B(1), B(2) of length 10**, and the stabiliser N_i of a line of B(i) has order 20 and is regular on its 20 points off l. Those 20 points form one H_{m₀}-orbit, so they lie in one H-orbit, and we number so that **the lines of B(i) meet O_i only**. Dually, l ∖ {c} consists of two orbits of length 10, and the stabiliser N′_j of a point of l ∖ {c} has order 20.

## 2. The four equations

Fix x_i ∈ O_i (i = 1, 2) and a line L_j in each of the two line orbits not through c (j = 1, 2), and put

D_ij = {h ∈ H : h x_i ∈ L_j}.

L_j meets each of the 10 lines of B(i) in one point off l, and h x_i, h′ x_i lie on the same line through c if and only if h⁻¹h′ ∈ N_i. So **|D_ij| = 10, and D_ij is a set of representatives of the left cosets of N_i** (|H : N_i| = 10). In Z[H]:

1. **Σ_j D_ij⁻¹ D_ij = 20 + H − N_i** (i = 1, 2);
2. **Σ_j D_1j⁻¹ D_2j = H**;
3. **Σ_i D_ij D_ij⁻¹ = 20 + H − N′_j** (j = 1, 2), where N′_j is the stabiliser of the point L_j ∩ l;
4. **Σ_i D_i1 D_i2⁻¹ = H**.

*Proof.* (1) The coefficient of h is the number of pairs (j, d) with d x_i ∈ L_j and d h x_i ∈ L_j, i.e. the number of lines not through c (each is d⁻¹L_j for exactly one pair) through x_i and h x_i. For h = 1 it is 20 (the lines through x_i other than x_i c). For h ∉ N_i the line joining x_i and h x_i does not pass through c, so it is 1. For h ∈ N_i ∖ {1} both points lie on the line x_i c, so it is 0.
(2) The same count for x₁ and h x₂: they lie on different lines through c (B(1) ≠ B(2)), so the line joining them does not pass through c: 1 for every h.
(3) The coefficient of h is the number of points off l on both L_j and h⁻¹L_j (as i and d run, d x_i runs over the 400 points off l once). For h = 1 it is 20. Otherwise the two lines meet in one point, which lies on l if and only if h⁻¹(L_j ∩ l) = L_j ∩ l, i.e. h ∈ N′_j.
(4) The same count for L₂ and h⁻¹L₁: their points on l lie in different orbits (the line orbits not through c correspond one-to-one to the point orbits on l ∖ {c}, since N′_j is regular on the 20 lines ≠ l through its point), so they meet off l: 1 for every h. ∎

These four equations are necessary conditions (we do not need sufficiency). In particular, from (1) and (2), **one line orbit (D₁₁, D₂₁) alone** must satisfy: the quotients d⁻¹d′ (d ≠ d′ in D_i1) are distinct and lie outside N_i, and the quotients d⁻¹d′ (d ∈ D₁₁, d′ ∈ D₂₁) are distinct.

## 3. The image in S: only Z₄ × Z₂

Let π : Z[H] → Z[S] be induced by H → H/P ≅ S, and E_ij = π(D_ij) = Σ_s E_ij(s) s, with E_ij(s) = |D_ij ∩ Ps|. Then Σ_s E_ij(s) = 10, and **0 ≤ E_ij(s) ≤ 5** (Ps meets exactly 5 left cosets of N_i, since |N_i ∩ P| = 5). Let W_i = π(N_i) and V_j = π(N′_j), subgroups of order 4 of S. The equations become

Σ_j E_ij⁻¹E_ij = 20 + 25 S − 5 W_i, Σ_j E_1j⁻¹E_2j = 25 S, Σ_i E_ij E_ij⁻¹ = 20 + 25 S − 5 V_j, Σ_i E_i1 E_i2⁻¹ = 25 S.

Every involution of H is a (c, l)-elation, so it fixes every line through c and every point of l: **W_i and V_j contain all involutions of S.** For S = Z₈ this forces W_i = V_j = Z₄; for S = Z₄ × Z₂, W_i = V_j = Ω(S) (the three involutions and 1); for S = Q₈, each of W₁, W₂, V₁, V₂ is one of the three subgroups Z₄, so there are 3⁴ = 81 combinations.

**Proposition 12.7 (computer).** The image equations have non-negative integer solutions only for **S ≅ Z₄ × Z₂** (W_i = V_j = Ω(S)): 65536 solutions (E₁₁, E₁₂, E₂₁, E₂₂). For S = Z₈ and for S = Q₈, in all 81 combinations (W₁, W₂, V₁, V₂), there is a contradiction in every case.

Programs ([`code/order200/`](../code/order200/)): `e200b.py` enumerates all vectors with the bounds above and joins them on their autocorrelations (it treats W₁ = W₂, V₁ = V₂; its Q8 log is incomplete). The independent `independent/pstage.cpp` treats all (W₁, W₂, V₁, V₂): Z₈ 0, **Q₈ 0 in all 81 combinations**, Z₄ × Z₂ 65536, and its list is equal, as a set, to the author's `Elist200_Z4xZ2.txt`.

So **S ≅ Z₄ × Z₂** from now on, and Ω = Ω(S) ≅ Z₂² consists of 1 and the three involutions of S.

## 4. The groups and the search

**The groups.** S ≅ Z₄ × Z₂ acts on P through φ : S → Aut P. For P ≅ Z₂₅, φ(s) = 7^{λ(s)} (7² ≡ −1 mod 25). For P ≅ Z₅², φ(S) is abelian of exponent dividing 4, and x⁴ − 1 splits into distinct linear factors over F₅, so φ(s) = diag(2^{λ₁(s)}, 2^{λ₂(s)}) in a suitable basis.

**N_i.** N_i ∩ P = U_i has order 5 (P ⊴ H), and N_i contains Ω (all involutions are (c, l)-elations and fix every line through c). So **N_i = U_i Ω**, and U_i is invariant under Ω. This uses only that Ω ≤ N_i, not that Ω is normal in H.

**Restrictions** (Lemma 4.1 and Proposition 2 of [`solvable.md`](solvable.md)). For P ≅ Z₅²:
- No element of Ω acts as −I: by Lemma 4.1 every subgroup of order 5 would consist of (c, l)-elations, so Σ a_j = 6 · 4 = 24, not 4.
- If an element of Ω inverts exactly one eigenline U₋ (a reflection), then U₋ consists of (c, l)-elations (Lemma 4.1), so a = 4 for U₋ and a = 0 for the other five subgroups (Σ a_j = 4): those are of flag type and fix no line through c other than l. U_i fixes the line c x_i ≠ l, so **U₁ = U₂ = U₋**. If two different eigenlines were inverted (by different elements of Ω), both would have a = 4, Σ a_j ≥ 8: impossible.

**Symmetry and normalisation.** The following maps preserve the four equations and the bounds: left translation (changing the base lines, which multiplies all E_ij on the left by the same element), the change of a base point x_i → s x_i for s ∈ S normalising U_i (right translation of E_i1, E_i2; it keeps N_i), automorphisms (p, s) ↦ (A p, α s) of H with α ∈ Aut S, A ∈ Aut P and φ ∘ α = A φ A⁻¹ (mapping U_i to A U_i), and the exchange of the two point orbits. A left translation by an element of P (which does not change E) puts **1 ∈ D₁₁**, once E₁₁(1) > 0 is arranged by a translation. Up to these maps there are **28 group cases** (4 with P ≅ Z₂₅, 24 with P ≅ Z₅²; some are isomorphic, see §5) and **361 inputs** (a case together with a column (E₁₁, E₂₁)); the 65536 solutions of §3 give 6656 distinct columns.

**The search.** For each input, a depth-first search for one line orbit (D₁₁, D₂₁): 20 elements, one from each of the 10 left cosets of N_i in each D_i1, with |D_i1 ∩ Ps| = E_i1(s), all quotients inside D_i1 distinct and outside N_i, and all quotients between D₁₁ and D₂₁ distinct (the end of §2). The search branches on the P-coset with the fewest candidates.

**Result: there is a contradiction in every case: no (D₁₁, D₂₁) exists for any of the 361 inputs.** Already one line orbit cannot be placed, so H does not exist. This proves Theorem 12.5. ∎

| program | inputs | nodes in total | largest input |
|---|---|---|---|
| `run200.py` + `rds3.cpp` (earlier lines `rds2.cpp`) | 361 (28 cases) | 10,637,401,902 | 1,205,600,501 |
| `independent/run_rev.py` + `lift.cpp` | 287 (20 classes) | 2,078,551,053 | 305,890,666 |

The heaviest inputs are those with P ≅ Z₅² and S acting trivially or almost trivially, with a column containing zeros (for example E₁₁ = (3,1,2,1,1,0,1,1), E₂₁ = (3,1,0,3,0,1,1,1)). When an element of S of order 4 or of Ω acts non-trivially on Z₂₅, an input ends after a few hundred nodes.

## 5. Independent re-computation and controls

**Independent re-computation** ([`code/order200/independent/`](../code/order200/independent/)), written from the equations of §2–§4 without importing the author's programs (except, for comparison only, the three provenance scripts below):
- `pstage.cpp`: the P-orbit stage for all (W₁, W₂, V₁, V₂) (§3).
- `cases_rev.py`: all homomorphisms S → GL(2, 5) (commuting A, B with A⁴ = B² = I) and all (φ, U₁, U₂) allowed by §4 (1512 triples), divided by the whole of GL(2, 5) × Aut S × the exchange of the orbits: **16 classes for Z₅², 4 for Z₂₅**. The author's 28 cases meet all 20 classes (with repetitions; none is missing).
- `gen_rev.py`: the column representatives under the symmetries of §4 (each generator is checked to preserve the set of columns): 287 inputs.
- `lift.cpp`: a different search (bit sets of forbidden elements updated incrementally, branching on the coset with fewest candidates). **All 287 inputs: contradiction in every case** (table above). `lift_slow.cpp` (forbidden sets rebuilt at every node) gives the same node count as `lift.cpp` on a control input.
- `heavy.py`: the 10 inputs of `run200.log` with more than 10⁸ nodes, with group and N_i rebuilt by the reviewer, searched with `lift.cpp`: **contradiction in all 10** (204,705,936 to 1,422,154,201 nodes).
- `cover.py`: for each of the author's 28 cases, the 6656 columns divided by the reviewer's symmetry group (including the part of GL(2, 5) that fixes the case): every orbit contains a representative that the author searched.
- `prov.py`: the provenance check of §6 (361/361 identical).

**Controls.** No plane of order 20 is known, so the controls use PG(2, q). There G_f = {(x, y) ↦ (x + f(d) y + b, y + d)} (f an additive bijection of GF(q)) fixes the flag ((1 : 0 : 0), z = 0) and is regular off the line and on the lines not through the point; its subgroups of index 2 have the shape of §1 (two point orbits off the line). For q = 4, 8, 16, with abelian and non-abelian G_f, the four equations hold in Z[H] and both searches find solutions (`ctl_rds2.py`, `independent/ctl_rev.py`); for f = 0 (not regular on lines) they find none, as expected.

## 6. History of the computation

We record two events of the first computation, because they bear on whether the final log is the output of a correct program.
- **A late-binding bug.** The first version of `run200.py` built the action of S on Z₅² with lambdas that referred to the loop variables (l1, l2) rather than to their values, so the Z₅² cases were built with a wrong action. This was noticed because the node counts disagreed with the Knuth estimates (`est200.py`). The lambdas were fixed (default arguments) and all Z₅² cases were re-run.
- **rds2 → rds3.** Midway, the search program `rds2.cpp` was replaced by `rds3.cpp` (about 2× faster, the candidate lists are passed down from the parent node). The search tree is the same: the same node count on the same input (1,135,241), identical control output, and equal node counts, column by column, for two isomorphic cases run one with each program (e.g. 44,196,556).
- **Provenance check.** `run200.log` has no time stamps, so its lines do not show which program made them. The reviewer recomputed **all 361 lines** from the inputs of the corrected `run200.py` with `rds3.cpp` (`independent/prov.py`): all 361 lines agree, solutions and node counts (the largest 1,205,600,501 and 1,116,951,676 included). A line made with the wrong action would have a different group and, in general, a different node count. So every line of the final log is the result of the corrected program, and the independent search of §5 confirms the result in any case.

## 7. What is not checked

- The list of groups of order 8 and the reduction of §1 are standard; the bound "at most 3 involutions" is Corollary 9.1 of [`parity.md`](parity.md).
- The case list and the symmetry reduction were made twice (the author's `cases()`, the reviewer's `cases_rev.py` without assuming the author's normal forms); they agree in the sense of §5.
- We use only one line orbit of the four equations; the other equations were not needed.
- The bound in the case of a homology of order 19 is not affected by this note.

## References

- D. E. Knuth, Estimating the efficiency of backtrack programs, Math. Comp. 29 (1975) 121–136.
