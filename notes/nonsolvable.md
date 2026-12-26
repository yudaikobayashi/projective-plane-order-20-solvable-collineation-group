# Non-solvable collineation groups of a projective plane of order 20

Π is a projective plane of order 20 and G = Aut Π. We use [`sylow.md`](sylow.md) and [`order7.md`](order7.md) (Lemmas 16–18, Proposition 19).

## Main results

**Theorem N1.** G has no subgroup isomorphic to a non-abelian simple group.

**Theorem N2.** If G is not solvable, then G has a subgroup isomorphic to SL(2, 5) (order 120, with a unique involution).

**This case does not occur:** G has no subgroup SL(2, 5) (Theorem SL of [`sl25.md`](sl25.md)). Hence **G is solvable** ([`solvable.md`](solvable.md)).

**Dependence.**
- **No computer result and not Kramer 1985.** In particular Proposition H7 and Theorem 7 are not used.
- The classification of finite simple groups (CFSG), through Lemma 16 of [`order7.md`](order7.md).
- The Sylow bounds of Theorem S.1 in [`sylow.md`](sylow.md) (Proposition 12 there uses Ghinelli–Jungnickel 2003).
- Standard group theory: subgroups of A₅ and PSL(2, 7), Schur multipliers of A₅, PSL(2, 7), PSL(2, 8), and the stability-group theorem (Kaloujnine; P. Hall): the automorphisms stabilising a normal series form a nilpotent group.

**Confidence** (our own estimates after an independent re-derivation; not peer reviewed): Proposition 20 (A₅) 95%; Theorem N1 93%; Theorem N2 90%.

## 1. A₅

**Proposition 20.** G has no subgroup isomorphic to A₅.

*Proof.* Let H ≅ A₅, H ≤ G.
- **Elements of order 3 are of antiflag type.** For ρ ∈ H of order 3, N_H(⟨ρ⟩) ≅ S₃ contains an involution inverting ρ. By Lemma 18 of [`order7.md`](order7.md), ρ is not of Fano type. Write (P_ρ, L_ρ) for its antiflag.
- **Klein groups.** Let V be a Klein four-group of H. The 5 Klein groups of H are conjugate, so they all have the same type (Lemma 17 of [`order7.md`](order7.md)). An element ρ of order 3 normalises exactly two of them, V and V′ (for ρ = (123): those of the point stabilisers of 4 and 5), and permutes the involutions of each cyclically.
- **Type (Z).** ρ fixes the common centre and common axis of V, a flag. But ρ fixes only P_ρ and L_ρ, with P_ρ ∉ L_ρ. Contradiction.
- **Type (K).** ρ fixes the common axis of V, so it is L_ρ; likewise for V′. So the 6 involutions of V ∪ V′ are elations with axis L_ρ. These elations (with 1) form a group, semiregular on the 400 points off L_ρ. Its intersection with H has order dividing gcd(60, 400) = 20, and contains V (so 4 divides it) and V′ ≠ V (so it is not V). So it has order 20. But A₅ has no subgroup of order 20. Contradiction.
- **Type (K′).** Dually, with common centre P_ρ and the group of elations with centre P_ρ, semiregular on the 400 lines not through P_ρ. Contradiction. ∎

## 2. No simple subgroups

*Proof of Theorem N1.* Let T ≤ G be non-abelian simple. |T| divides |G|, so by Lemma 16 of [`order7.md`](order7.md), T is one of A₅, PSL(2, 7), A₆, PSL(2, 8), A₇, PSL(2, 19).
- A₅: Proposition 20.
- A₆ and A₇ contain A₅. PSL(2, 19) contains A₅ (PSL(2, p) contains A₅ when p ≡ ±1 mod 10; here 19 ≡ −1). Proposition 20.
- PSL(2, 7): Proposition 19 of [`order7.md`](order7.md) (by hand).
- PSL(2, 8): its Sylow 2-subgroup is Z₂³, with 7 involutions. A 2-subgroup of G has at most 5 involutions (Theorem 14 Step 1 and Lemma 13 of [`sylow.md`](sylow.md); see Step 2 of [`order7.md`](order7.md)). ∎

## 3. Minimal non-solvable subgroups

*Proof of Theorem N2.* Let X ≤ G be non-solvable with all proper subgroups solvable, and R its largest solvable normal subgroup.

**Step 1: X is perfect and X/R is minimal simple.**
- If X′ < X, then X′ is solvable and X/X′ abelian, so X is solvable. So X = X′.
- Proper subgroups of X/R are images of proper subgroups of X, hence solvable. A minimal normal subgroup M/R of X/R is not solvable (R is the solvable radical), so M = X. So X/R is characteristically simple, T^k; if k ≥ 2, T × 1 is a non-solvable proper subgroup. So X/R is simple, and all its proper subgroups are solvable.
- |X/R| divides |G|. By Lemma 16, X/R ∈ {A₅, PSL(2, 7), PSL(2, 8)}: A₆, A₇ and PSL(2, 19) contain A₅, so they are not minimal simple.

**Step 2: R ≤ Z(X).**
- The chief factors of X inside R are elementary abelian. By Theorem S.1 (|G| divides 2⁴ · 3³ · 5² · 7 · 19), |R| divides:
  - 2² · 3² · 5 · 7 · 19 if X/R ≅ A₅ (60 = 2² · 3 · 5);
  - 2 · 3² · 5² · 19 if X/R ≅ PSL(2, 7) (168 = 2³ · 3 · 7);
  - 2 · 3 · 5² · 19 if X/R ≅ PSL(2, 8) (504 = 2³ · 3² · 7).
- So each chief factor is Z_p (p ∈ {2, 3, 5, 7, 19}), Z₂², Z₃² or Z₅², and Z₅² can occur only if X/R is PSL(2, 7) or PSL(2, 8) (for X/R ≅ A₅ the 5-part of |R| is at most 5).
- **X acts trivially on every chief factor in R.** Let N be the kernel of the action of X on a chief factor, and suppose N ≠ X. Then N ≤ R: otherwise NR = X (X/R is simple), and X/N ≅ R/(R ∩ N) would be solvable and perfect, hence trivial. So X/N has the quotient X/R, and |X/R| divides |X/N|.
  - Z_p, Z₂², Z₃²: the automorphism groups GL(1, p), GL(2, 2), GL(2, 3) are solvable, but X/N is perfect and non-trivial. Contradiction.
  - Z₅²: GL(2, 5) is not solvable (it contains SL(2, 5)), so this case needs the order: |GL(2, 5)| = 480 is not divisible by 7, but |X/R| ∈ {168, 504} is. Contradiction.
- So X, acting on R by conjugation, stabilises a normal series of R with trivial action on the factors. By the stability-group theorem (Kaloujnine; P. Hall) the image of X in Aut(R) is nilpotent. It is also perfect, so it is trivial. So **X centralises R**.
- (Here the Sylow bounds matter: with a 5-part 5³, GL(3, 5) ⊇ A₅ would allow a non-trivial action; with a 19-part 19², GL(2, 19) ⊇ SL(2, 5) would. For X/R ≅ A₅ a chief factor Z₅² would also allow one, through SL(2, 5) ≤ GL(2, 5); it is excluded because 5³ ∤ |G|.)

**Step 3: the possible X.** X is a perfect central extension of X/R, hence a quotient of its Schur cover. The Schur multipliers of A₅, PSL(2, 7), PSL(2, 8) are Z₂, Z₂, 1. So X ∈ {A₅, SL(2, 5), PSL(2, 7), SL(2, 7), PSL(2, 8)}.
- A₅, PSL(2, 7), PSL(2, 8): Theorem N1.
- SL(2, 7): its central involution commutes with an element of order 7. This contradicts Proposition 11 (item 1) of [`sylow.md`](sylow.md).
- So X ≅ SL(2, 5). ∎

*Remark.* The case SL(2, 5) is removed in [`sl25.md`](sl25.md). Its central involution z is an elation with centre C and axis ℓ, and X fixes the flag (C, ℓ). Its elements of order 3 commute with z, so they fix a flag and are of Fano type; they are inverted only by elements of order 4, so Lemma 18 does not apply; [`sl25.md`](sl25.md) uses orbit counting instead.

## References

- Finite simple groups: CFSG; subgroups and Schur multipliers of A₅, PSL(2, 7), PSL(2, 8) as in the ATLAS of Finite Groups (Conway et al., 1985).
- P. Hall, Some sufficient conditions for a group to be nilpotent, Illinois J. Math. 2 (1958) 787–801 (stability groups of normal series).
