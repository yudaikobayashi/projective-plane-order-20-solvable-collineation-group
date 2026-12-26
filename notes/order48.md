# No collineation group (Z₄ × Z₄) ⋊ Z₃

**Theorem 48.** A projective plane of order 20 has no collineation group isomorphic to (Z₄ × Z₄) ⋊ Z₃ (order 48).

**Corollary.** By Corollary 16.2a of [`charparity2.md`](charparity2.md), a {2, 3}-subgroup of Aut Π has order ≤ 36. (Later: there is no group of order 36 either, Theorem 36 of [`order36.md`](order36.md), so the order is ≤ 27.)

**Proposition 40a** (§5, by hand). If H ≤ Aut Π has order 40 and τ ∈ H has order 5, then a_τ ∈ {0, 4} (τ fixes 1 + 5a_τ points; [`order4.md`](order4.md) §4 gives a_τ ∈ {0, 2, 4}). This removes one of the three cases of order 40; the other two are not settled here. (Later: they are, Theorem 40 of [`order40.md`](order40.md).)

| part | method |
|---|---|
| the model (§1, §2) | by hand; checked on PG(2, 16) |
| no array (§3) | computer, two independent programs (C++ and Rust, different normal forms and splits); the number of rows also in Python |
| Theorem 48 | the two parts above, with Theorem C of [`order4.md`](order4.md) and Lemma 16.1 of [`charparity2.md`](charparity2.md) |
| Proposition 40a | by hand; exhaustive check of the last step |

## 1. Setting

Let G = S ⋊ ⟨ρ⟩ with S ≅ Z₄ × Z₄ and ρ of order 3 acting without fixed points on S. Put Ω = Ω₁(S) ≅ Z₂² and K = G/Ω ≅ A₄ (ρ acts non-trivially on Ω ≅ S/2S, since the kernel of GL(2, Z/4) → GL(2, 2) is a 2-group).

- By Theorem C6 of [`order4.md`](order4.md), all involutions are (C, ℓ)-elations with one centre C and axis ℓ, Ω ≤ E(C, ℓ), and G fixes the flag (C, ℓ).
- By Lemma 16.1 of [`charparity2.md`](charparity2.md), the stabiliser in S of a point R ∈ ℓ ∖ {C} has order ≤ 4; it contains Ω, so it is Ω. Hence the stabiliser of R in K has order 1 or 3, the K-orbits on ℓ ∖ {C} have length 12 or 4, and 20 = 12 + 4 + 4 or 4 · 5. An orbit of length 4 contains exactly one fixed point of ρ (the stabilisers of its points are the four Sylow 3-subgroups of K), an orbit of length 12 none; so ρ fixes f = 2 or f = 5 points of ℓ ∖ {C}.
- **f = 2.** ρ fixes at least 2 of the 20 lines ≠ ℓ through C (20 ≡ 2 mod 3), and on such a line m at least 2 of the 20 points ≠ C. Two of these points and two fixed points of ℓ ∖ {C} form a quadrangle, so the fixed points and lines of ρ form a subplane, of order q with q + 1 = f + 1 (the fixed points on ℓ). By Bruck's bound (q² = 20 or q² + q ≤ 20), q = 5 is impossible. So **q = 2: ρ fixes a Fano subplane**, ℓ ∖ {C} is one orbit of length 12 (stabiliser Ω) and two of length 4 (stabiliser Ω ⋊ Z₃ ≅ A₄), and dually for the lines ≠ ℓ through C. (This is the shape of §6 of [`charparity2.md`](charparity2.md).)
- Off ℓ: 7 regular point orbits and 4 orbits of length 16 (stabiliser Z₃); dually for lines not through C. (Not used below.)

**Classes.** A point class is an Ω-orbit of points off ℓ (4 points on one line through C, 5 classes on each such line); a line class is an Ω-orbit of lines not through C (4 lines through one point of ℓ, 5 classes through each point R ≠ C of ℓ).
- For a line m ≠ ℓ through C and R ∈ ℓ ∖ {C}, joining with R gives a bijection β_{m,R} from the 5 point classes on m to the 5 line classes through R.
- Two point classes on different lines through C are joined by 16 lines, which form exactly 4 line classes. Two point classes on one line through C share none.

So the classes form a symmetric transversal design STD₄[20; 5] on which K acts.

**Line classes through a point of a short orbit.** Let R_a be a point of a short orbit on ℓ, fixed by ρ. As Fix(ρ) is a Fano subplane, ρ fixes exactly 2 of the 20 lines ≠ ℓ through R_a. The stabiliser Ω ⋊ ⟨ρ⟩ ≅ A₄ of R_a permutes the 5 line classes through R_a through ⟨ρ⟩. If ρ fixes a class, Ω ⋊ ⟨ρ⟩ acts on its 4 lines as A₄ on 4 points and ρ fixes exactly one of them; if not, ρ fixes none of its lines. So ρ fixes exactly 2 classes: **ρ acts on the 5 line classes through R_a as 3 + 1 + 1**: three classes in one regular K-orbit, and two fixed ones.

The K-orbits of line classes are: 5 regular ones through the long orbit of ℓ; for each short orbit, one regular orbit and two of length 4. That gives 7 · 12 + 4 · 4 = 100.

## 2. The array

Take a line m₀ of the long orbit of lines through C (K is regular on this orbit), and its point classes X₀, …, X₄ (the **levels**). For R ∈ ℓ ∖ {C} write β(i, R) for the line class through R that meets X_i. Label the line classes:
- for R = gR₀ in the long orbit: β(i, gR₀) = gY_j with j ∈ {0, …, 4};
- for R = gR_a in a short orbit (slot = the coset gP, P = ⟨ρ⟩): the value is an element k of the coset (line class kY_a), 3 choices, or one of the two fixed classes of R.

So there are 12 + 4 + 4 = 20 **slots**, and in each slot the levels are mapped bijectively to the 5 values.

The condition: for u ∈ K ∖ {1} and all levels i, i′, the point classes X_i and uX_{i′} lie on different lines through C, so they share exactly 4 line classes:

  E_u(i, i′) = #{R : β(i, R) = u · β(i′, u⁻¹R)} = 4.

(E₁(i, i′) = 0 for i ≠ i′ is the bijectivity in each slot.) The total is consistent: Σ_{u ≠ 1} Σ_{i, i′} E_u(i, i′) = 11 · 25 · 4 = 1100, of which the long slots give 660 and the short ones 440, whenever every slot is a bijection.

This depends only on K and on the orbit shapes; the lift from K to G is not used. **If no 5 × 20 array with these properties exists, G does not occur.**

Symmetries: Aut(A₄) ≅ S₄, the choice of base points (a right translation in the long orbit), a permutation of the 5 values in the long slots, in each short orbit the choice of Y_a and the swap of the two fixed classes, the swap of the two short orbits, and a permutation of the levels.

**Check of the model.** PG(2, 16) contains G: with F₁₆ = F₂[θ]/(θ⁴ + θ + 1) and F₄ ⊂ F₁₆, the maps T_b : (x, y) ↦ (x + b, y + θbx) (b ∈ F₄), M_a : (x, y) ↦ (ax, a²y) (a ∈ F₄^×) and Ω = {y ↦ y + w : w ∈ θF₄} generate (Z₄ × Z₄) ⋊ Z₃ with Ω a group of elations. The same construction gives a 4 × 16 array (n = 16, 4 levels, 12 long slots and one short orbit), and for every u, i, i′ the number of common line classes in the plane equals E_u(i, i′) = 4 (`pg16_control.py`).

## 3. The searches

**Rows.** A row (one level) is a choice of a value in each slot with E_u(i, i) ≤ 4 for all u ≠ 1. There are **5,458,492,800 rows** (with ordered columns). This number agrees in three programs: `a4std.cpp`, `check_rows.py` (Python, A₄ as affine maps of F₄) and `rk48.rs`.

**Program 1** (`a4std.cpp`, C++). 5,836 row representatives under part of the symmetries. For each, rows 2 to 5 by depth-first search on the long slots and table look-up for the short ones.

| representatives | row 2 | row 3 | row 4 | arrays of 5 rows |
|---|---|---|---|---|
| 0 … 2917 | 5,187 | 96 | 0 | 0 |
| 2918 … 4112 | 3,232 | 0 | 0 | 0 |
| 4113 … 4973 | 2,691 | 0 | 0 | 0 |
| 4974 … 5835 | 4,260 | 192 | 0 | 0 |
| **all 5,836** | **15,370** | **288** | **0** | **0** |

Plant control: a random array is planted by replacing the targets with its own sums; the search finds it (6 of 6).

**Program 2** (`independent/rk48.rs`, Rust). Written after deriving the model again, without reading Program 1.
- Rows: the long part as a set partition first, its normal form under all symmetries, then the short part up to its stabiliser. **2,953 row representatives** (the orbit sizes add up to the total number of rows).
- Rows compatible with row 1: depth-first search on the long part, meeting in the middle for the two short orbits. Rows 3 and further: cliques in the compatibility graph.
- Result: **14,615 compatible rows, 156 compatible pairs, no triple**. At most 3 rows; no array.

The counts of representatives and of compatible rows differ from Program 1 because the normal forms differ (Program 2 uses all symmetries). Both programs find at most 3 rows.

Checks of Program 2:
- The invariance E_{φ(u)}(Ta, Tb) = E_u(a, b) under all 2,488,320 symmetries T, on 2000 random pairs.
- PG(2, 16): 35 representatives, 295 compatible rows, 468 pairs, 156 arrays of 4 rows; the array of the plane is among them, whichever row is taken as row 1.
- Plant control: 30 of 30 (from the arrays of PG(2, 16)) and 30 of 30 (n = 20, from the compatible pairs).
- `py_compat.py` (NumPy, A₄ and E_u written again, the long part by brute force over 4¹²): the counts of compatible rows and pairs for 4 representatives agree with Rust.

## 4. What remains

The {2, 3}-groups of order 36 (Corollary 11.3 of [`charparity.md`](charparity.md)) are the next case. The bound |Aut Π| ≤ 50 (Theorem H100c of [`h100c.md`](h100c.md)) comes from the {2, 5}-groups and is unchanged.

## 5. Proposition 40a

Let H ≤ Aut Π have order 40. By Theorem C of [`order4.md`](order4.md) the Sylow 2-subgroup is S ≅ Z₄ × Z₂; Ω = Ω₁(S) ≅ Z₂² consists of (c, l)-elations, H is semiregular off l (Corollary A2), and S/Ω is semiregular on l ∖ {c} and on the lines ≠ l through c (§4 there, which also gives a_τ ∈ {0, 2, 4}). Let τ have order 5 and suppose a_τ = 2, i.e. τ fixes c and exactly 10 points of l ∖ {c}.

Put T = ⟨τ⟩Ω (order 20, index 2) and take s ∈ H ∖ T (order 4, s² ∈ Ω).
1. The 10 points of l ∖ {c} not fixed by τ form two T-orbits of length 5, exchanged by s (s cannot preserve an orbit of length 5 of τ, since S/Ω is semiregular on l ∖ {c}). Dually, τ fixes 10 lines ≠ l through c, and the other 10 form two T-orbits of length 5, exchanged by s.
2. For R ∈ l fixed by τ, T is regular on the 20 lines ≠ l through R (H is semiregular on lines not through c). So **a line through R meets each T-orbit of points off l in exactly one point**.
3. Let m₀ be a line through c not fixed by τ, x ∈ m₀ ∖ {c}, X = Tx (20 points, 4 on each of 5 lines through c). Let R₀ be a point of l ∖ {c} not fixed by τ, L̄₁, …, L̄₅ the Ω-classes of lines through R₀, p_j the number of points of X on a line of L̄_j and q_j that on a line of s⁻¹L̄_j. Then Σ p_j = Σ q_j = 5.
4. The 320 ordered pairs (y, y′) in X on different lines through c are joined by lines not through c, which by 2 pass through a point of l ∖ {c} not fixed by τ. Counting over the two orbits: 20 Σ p_j(p_j − 1) + 20 Σ q_j(q_j − 1) = 320, so **Σ p_j² + Σ q_j² = 26**.
5. sX is a T-orbit on the other five lines (by 1), so the 400 ordered pairs between X and sX are joined by lines not through c. 200 of them are joined through the 10 points fixed by τ (by 2: 20 lines through each, one pair on each), the other 200 through the points not fixed. A line of L̄_j has p_j points of X and q_j points of sX; a line of s⁻¹L̄_j has q_j points of X and, as s² ∈ Ω, p_j points of sX. This gives 40 Σ p_j q_j = 200, so **Σ p_j q_j = 5**.
6. With a_j = p_j + q_j and d_j = p_j − q_j: Σ a_j = 10, Σ a_j² = 36, Σ d_j = 0, Σ d_j² = 16, d_j ≡ a_j (mod 2). The only solutions of Σ a = 10, Σ a² = 36 are (4, 4, 2, 0, 0) and (5, 3, 1, 1, 0) up to order. In the first, the d_j are even with d_j² ∈ {0, 4, 16} and d_j = 0 where a_j = 0 (|d_j| ≤ a_j), so at most three d_j are non-zero and Σ d² = 16 forces one d = ±4, the others 0, and Σ d ≠ 0. In the second, four d_j are odd, so Σ d² ≡ 4 (mod 8). Contradiction. ∎

An exhaustive check over all 126² pairs of compositions (p, q) of 5 into 5 parts finds no solution of Σ p² + Σ q² = 26, Σ pq = 5 ([`code/order40/audit_checks.py`](../code/order40/audit_checks.py)).

## References

- [`order4.md`](order4.md) (Corollary A2, Theorem C, §4), [`charparity.md`](charparity.md) (Corollary 11.3), [`charparity2.md`](charparity2.md) (Lemma 16.1, Corollary 16.2a, §6), [`h100c.md`](h100c.md).
- R. H. Bruck, Difference sets in a finite group, Trans. Amer. Math. Soc. 78 (1955) 464–481 (a proper subplane of order m of a plane of order n has m² = n or m² + m ≤ n).
