# GH(20; EA(4)): status in the literature, invariants, and the lifting to order 20

> One of the approaches that did not work; see the [README](../README.md) of this folder. The pseudo-models PM1–PM10 it refers to are defined [there](../README.md#pseudo-models). Programs referred to below are in [`../code/gh20-ea4/`](../code/gh20-ea4/). This note is reproduced from the working record with file paths adapted; its content is unchanged unless marked *[edited]*.

This note continues [`cl-transitive-planes-of-order-20.md`](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture/blob/main/notes/cl-transitive-planes-of-order-20.md) (Proposition 2.3 there). It does not change any earlier note.

**Result in one paragraph.** We did not prove that GH(20; EA(4)) does not exist. In the sources we could read or look up it is an open case (2010; 2015 according to a secondary source). For every odd m we derive the invariants of a GH(4m; EA(4)) that come from the three Hadamard matrices (Proposition 2.1: integer matrices p with p pᵀ = m²I, a composition law, a formula for the 3-row types, a tournament T with A Aᵀ ≡ I mod 2, congruences modulo 8). None of them gives a contradiction, and none can for a reason that we make explicit: **every statement that holds for all odd m is satisfied by a GH(12; EA(4))**, which exists (we computed one and checked all invariants on it). On the lifting side, every one of the 784 three-row types of a GH(20; EA(4)) can be lifted to Z_2² × Z_5 (computed), so there is no obstruction on three rows.

Notation. Q = Z_2² with elements 0, 1, 2, 3 and addition XOR; χ_1, χ_2, χ_3 its non-trivial characters, χ_3 = χ_1χ_2. A GH(n; EA(4)), n = 4m, is an n × n matrix (q_i(j)) over Q such that for i ≠ l every element of Q occurs m times among the q_i(j) + q_l(j); we normalise row 0 and column 0 to zero. H_α = (χ_α(q_i(j))) for α = 1, 2, 3. Equivalently: H_1, H_2 are Hadamard matrices of order n and H_1 ∘ H_2 = H_3 is a Hadamard matrix.

## 1. Literature

| source | what it says | read? |
|---|---|---|
| Akiyama, Suetake, Tanaka, RIMS Kôkyûroku 1687 (2010) 131–138 | GH(20; EA(4)) is the smallest case over EA(2^t), t ≥ 2, about which little is known; no example; announced: the automorphism group of a class-regular STD_5[20; 4] has order 2^α or 2^α·3; a (4, 12; 5)-difference matrix over EA(4) (12 rows), the best known before had 9 rows | read |
| P. Lampio, doctoral thesis, Aalto University 2015 (ISBN 978-952-60-6471-0), Table 3.1 | marks GH(20; EA(4)) with "?" | **not read** (the server refused automated access); the statement is taken from the catalogue file of a public repository (GeXi-hub/hadamard-existence-atlas, entry GH-20-4: "open-historical, 2015 Table 3.1") |
| Harada, Lam, Tonchev, *Symmetric (4,4)-nets and generalized Hadamard matrices over groups of order 4* (2005) | classification for order 16 only | not read (search result) |
| de Launey, *Handbook of Combinatorial Designs*, 2nd ed., V.5 | table of GH matrices | not read |

Three further searches (2010–2026: "GH(20; EA(4))", "STD_5[20;4]", "OA(80, 20, 4, 2)", pairs of Hadamard matrices with Hadamard entrywise product) found no construction and no non-existence proof. This is not a complete search. We therefore treat the existence as open, with the caveat that the last primary source we read is from 2010.

## 2. Invariants for every odd m

Let (q_i(j)) be a GH(4m; EA(4)), m odd, normalised. For α ≠ β in {1, 2, 3} put

W_{αβ} = (1/4)·H_α H_βᵀ,  p_{αβ} = W_{αβ} without row 0 and column 0 (size N = 4m − 1).

**Proposition 2.1.**
(a) W_{αβ} is an integer matrix, W_{αβ} = [m] ⊕ p_{αβ}, W_{αβ}W_{αβ}ᵀ = m²I, p_{βα} = p_{αβ}ᵀ. The matrix p_{αβ} has zero diagonal and all row and column sums equal to m.
(b) (composition) W_{αβ}W_{βγ} = m·W_{αγ} for distinct α, β, γ; and H_β = (1/m)·W_{αβ}ᵀ H_α.
(c) (3-row types) For rows i ≠ l (both ≠ 0) and a, b ∈ Q, the number of columns j with (q_i(j), q_l(j)) = (a, b) is
 N_{il}(a, b) = (m + Σ_{α≠β} p_{αβ}(i, l) χ_α(a) χ_β(b))/4 (sum over the six ordered pairs).
(d) (tournament) Let A = p_{12} mod 2. Then A + Aᵀ = J − I, i.e. A is the adjacency matrix of a tournament T on the N rows, and A Aᵀ ≡ I (mod 2): every out-degree is odd and any two out-neighbourhoods meet in an even number of vertices. Moreover p_{23} ≡ p_{31} ≡ A and p_{21} ≡ p_{32} ≡ p_{13} ≡ Aᵀ (mod 2). Over F_2, A² + A + I = J.
(e) (triples) For distinct rows i, l, k ≠ 0: Σ_j χ_α(q_i)χ_α(q_l)χ_α(q_k) ≡ 4 (mod 8), and for distinct α, β, γ: Σ_j χ_α(q_i)χ_β(q_l)χ_γ(q_k) = 4s with s ≡ 1 + p_{αβ}(i, l) + p_{αγ}(i, k) + p_{βγ}(l, k) (mod 2).

*Proof.* (a) The rows h of H_α and h' of H_β (not row 0) are ±1 vectors with sum 0, so each has 2m entries −1; their distance is even and h·h' ≡ n ≡ 0 (mod 4). Row 0 of each matrix is the all-ones vector, so W(0, l) = W(i, 0) = 0 for i, l ≠ 0 and W(0, 0) = m. W Wᵀ = H_α H_βᵀH_β H_αᵀ/16 = n²I/16. Diagonal: Σ_j χ_α(q_i)χ_β(q_i) = Σ_j χ_γ(q_i) = 0. Row sums: Σ_l (H_αH_βᵀ)(i, l) = Σ_j χ_α(q_i(j)) Σ_l χ_β(q_l(j)), and the columns of H_β other than column 0 have sum 0 (H_βᵀH_β = nI and row 0 is all ones), so the sum is n·χ_α(q_i(0)) = n; subtracting W(i, 0) = 0 gives m. Columns likewise.
(b) H_βᵀH_β = nI.
(c) Fourier inversion on Q × Q: the transform of N_{il} at (α, β) is Σ_j χ_α(q_i)χ_β(q_l), which is 4m at (1, 1), 0 if exactly one of α, β is trivial (rows are balanced), 0 if α = β ≠ 1 (H_α is Hadamard), and 4p_{αβ}(i, l) otherwise.
(d) Write χ_α(q) = (−1)^{x^α} with x^α ∈ F_2^n, so x^3 = x^1 + x^2. For rows i, l ≠ 0: (H_αH_βᵀ)(i, l) = n − 2·wt(x^α_i + x^β_l) = −4m + 4|x^α_i ∧ x^β_l|, so p_{αβ}(i, l) ≡ 1 + x^α_i·x^β_l (mod 2), m being odd. For i ≠ l: x^α_i·x^α_l = m ≡ 1 for each α (two rows of a normalised Hadamard matrix agree in −1 on m columns). Hence x^1_i·x^2_l + x^2_i·x^1_l = x^3_i·x^3_l + x^1_i·x^1_l + x^2_i·x^2_l ≡ 1: exactly one of p_{12}(i, l), p_{12}(l, i) is odd. Also x^2·x^3 = x^2·x^1 + x^2·x^2 gives p_{23}(i, l) ≡ p_{21}(i, l) + 1 ≡ p_{12}(i, l), and similarly for the others. A Aᵀ ≡ I follows from p pᵀ = m²I. Since the row sums are odd, AJ = J, and Aᵀ = A + J + I gives A Aᵀ = A² + J + A.
(e) For ±1 vectors u, v, w of length n: Σ(1 + u)(1 + v)(1 + w) ≡ 0 (mod 8), so u·v·w-sum ≡ −n − Σu − Σv − Σw − u·v − u·w − v·w (mod 8). Insert the sums 0 and the inner products 0 (same α), respectively 4p. ∎

**Remark 2.2 (what the invariants allow).** For m = 5 a row of p_{αβ} is an integer vector of length 19 with a zero at the diagonal place, sum 5, sum of squares 25, and an odd number of odd entries; for example (5), (4, 2, −2, 1), (3, 3, 2, −1, −1, −1) (other entries 0), and many others. The tournament condition in (d) is satisfied by the doubly regular tournaments (Paley tournament on 4m − 1 points when 4m − 1 is a prime power: 11 for m = 3, 19 for m = 5). So (a)–(e) do not exclude m = 5.

**Proposition 2.3 (the pseudo-model m = 3).** A GH(12; EA(4)) exists, and it satisfies (a)–(e). Hence GH(4m; EA(4)) is not excluded for all odd m, and an argument for m = 5 must use a property that distinguishes 5 from 3 and from 1.

*Proof.* The matrix in `gh12.json` (found by `gh12.py` in under a second by a depth-first search without backtracking) has the difference property for rows and columns; `gh12.py` and `inv12.py` check (a)–(e) on it. The existence for order 12 is classical (Seberry; not read). ∎

(m = 1 is the multiplication table of F_4, read in the additive group. Since 5 ≡ 1 (mod 4), a congruence condition on m modulo 4 does not separate 5 from 1. Modulo 8 the residues 1, 3, 5 are distinct, but we found no condition modulo 8 in §2 that separates 5 from both 1 and 3.)

## 3. Lifting to Z_2² × Z_5: three rows

A lift is a matrix (a_i(j)) over Z_5 such that for all i ≠ l the difference a_i − a_l is a bijection onto Z_5 on each of the four classes of columns {j : q_i(j) + q_l(j) = c}. For three rows 0, i, l (row 0 normalised to a_0 = 0, q_0 = 0) the columns have a type table N(a, b) as in Proposition 2.1(c): a 4 × 4 table of non-negative integers whose row sums, column sums and "symbol" sums (a + b = c) are all 5. A lift of the three rows is a choice of (b_j, c_j) ∈ Z_5² such that b is bijective on every row class, c on every column class and c − b on every symbol class.

**Proposition 3.1 (computed).** There are exactly 784 such tables, and each of them has a lift.

So the lifting has no obstruction on three rows; an obstruction, if there is one, needs at least four rows, and we have no type-level statement there. By Theorem 3.1 of the previous note, the conditions that a lift imposes on the F_5-ranks are consequences of the lift identities themselves, so they do not help either.

## 4. Small searches (not claims)

`rowdfs.c` builds the rows one at a time (random order, a few candidates per level, limited backtracking). Order 12: complete in under a second. Order 20: two runs of 200 seconds reached 10 rows (9 rows within one second, the 10th after 30 to 90 seconds). The published record is 12 rows. A simulated annealing on the whole matrix (`sa.c`) did not even find order 12. These runs say only that order 20 is much harder than order 12; they are not evidence for non-existence.

## 5. What was tried, and the pseudo-models

| idea | outcome | passed by |
|---|---|---|
| binary codes of H_1, H_2, H_3 (n ≡ 4 mod 8) | each row space is all even vectors vanishing at column 0; no condition | every Hadamard matrix of order 4m, m odd |
| the additive code over F_4 of the rows, trace-Hermitian form | Gram matrix J − I of rank 4m − 2; dimension 4m − 2; no condition | m = 1, 3 |
| integrality and orthogonality of W_{αβ} (Prop. 2.1(a), (b)) | rational orthogonal matrices with denominator m; no contradiction | m = 1, 3; rational equivalence (pseudo-model 1) |
| tournament with A Aᵀ ≡ I | exists (Paley) | m = 1, 3, and the Paley tournament on 19 points |
| congruences modulo 8 for triples | consistent | m = 1, 3 |
| non-negativity of N_{il} (Prop. 2.1(c)) | a system of linear inequalities on six entries; no contradiction found by hand | m = 3 |
| three-row lifting to Z_5 | always possible (784 tables) | — |
| group-developed matrices | not examined by us; excluded by the announced theorem of Akiyama–Suetake–Tanaka (no automorphism of order 5) if that is right | — |

In the terms of the README: all statements of §2 are passed by pseudo-model 4 in the form "m = 3" (the same statements hold for a real object of the neighbouring size), and (a), (b) also by pseudo-model 1.

## 6. Programs (folder [`../code/gh20-ea4/`](../code/gh20-ea4/))

- `gh12.py`: finds a GH(12; EA(4)), writes `gh12.json`, checks Proposition 2.1(a), (b), (d).
- `inv12.py`: checks Proposition 2.1(c), (e) and the parity statement of (d) on `gh12.json` and on the two 10-row partial matrices of order 20 (`r20_a.txt`, `r20_b.txt`; for partial matrices only the statements about rows apply).
- `lift3.py`: Proposition 3.1.
- `rowdfs.c`, `sa.c`: the searches of §4. Each run was at most 200 seconds on one thread, two at a time.

## 7. Open

1. Existence of GH(20; EA(4)). A complete classification of the pairs (H_1, H_2) with H_1 in one of the three classes of order 20 is a large computation, which we did not start.
2. A four-row obstruction to the lifting.
3. Whether the three matrices H_α of a liftable GH(20; EA(4)) are restricted to some of the three equivalence classes of Hadamard matrices of order 20.
