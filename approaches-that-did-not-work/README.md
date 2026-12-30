# Approaches that did not work: GH(20; EA(4)) and (C, ℓ)-transitive planes of order 20

What was tried in December 2026 to exclude (C, ℓ)-transitive planes of order 20 through the generalized Hadamard matrix GH(20; EA(4)), and why it stopped. The published part on (C, ℓ)-transitive planes of order 20 is [this note](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture/blob/main/notes/cl-transitive-planes-of-order-20.md).

**Not peer reviewed, not formalised. Derivations and programs were made by AI (Claude, Anthropic). Most items were examined once.** Nothing in this folder proves or disproves the existence of a plane, and nothing outside this folder depends on it.

Labels in the notes: [lit] read in a primary source; [rec] taken from earlier working records; [comp] computed; [hand] hand argument, not independently re-checked unless stated; [est] estimate; [mem] from memory, not checked.

## Pseudo-models

We call *pseudo-model* an object that is not a projective plane of order n but shares a large part of the structure of one. An argument that a pseudo-model satisfies cannot prove non-existence. Before working on an idea, check that it uses a property that each of them lacks. The numbering is that of the working records; those not needed here are left out.

| | pseudo-model | definition | what it passes | how to kill it |
|---|---|---|---|---|
| PM1 | rational / p-local equivalent | a rational matrix A with A Aᵀ = AᵀA = nI + J (exists whenever Bruck–Ryser holds); more strongly, p-adic integral solutions for every p (the genus of the lattice) | everything functorial in A over Q or Z_p: Hasse invariants, Hermitian forms, Smith forms locally, characteristic polynomials, ranks of linear functors, local lattice invariants | use integrality *globally* (classes, positions of entries), not only locally |
| PM4 | the case m = 1 | for n = pm with p ∥ n: the same argument applied with m = 1, i.e. to a plane of prime order p, where planes exist | every argument that does not use m > 1. Such an argument would prove something false, or prove that all planes of prime order are Desarguesian. Neighbouring sizes play the same role (n = 2 for order 10: Fano plane, [8, 4, 4] code; m = 3 for GH(4m; EA(4)), see PM9) | use m > 1 essentially, or be empty for prime orders |
| PM9 | GH(12; EA(4)) | the generalized Hadamard matrix of order 12 over Z₂², which exists | every invariant of GH(4m; EA(4)) derived for all odd m (relevant because a (C, ℓ)-transitive plane of order 20 gives a GH(20; EA(4))) | use m = 5 |

## Methods

10 rows. Columns: *why it stopped*; *stopped by*: a pseudo-model (previous section) or the kind of fact ("automatic" = holds in every plane-like object for a formal reason; "restatement" = equivalent to the original problem; "size" = beyond computation; "wrong direction" = gives upper bounds where lower bounds are needed); *odds*: the subjective estimate recorded at the time that the direction leads to non-existence ("—" = none recorded). "This row only" means that no note describes the idea further. The identifiers are those of the working records.

| id | method | aim | why it stopped | stopped by | odds | note |
|---|---|---|---|---|---|---|
| X2 | Signature, Hermitian and Smith conditions on orbit matrices (order 34, p = 11, 31; order 20) | delete collineation types | automatic from the integral orbit matrix equations | PM1 | — | this row only |
| G1 | Binary codes of the three Hadamard matrices | contradiction in GH(20; EA(4)) | the same for every Hadamard matrix of order 4m, m odd | PM9 | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G2 | Additive code over F₄ with the trace-Hermitian form | the same | no condition | PM9 | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G3 | Integral orthogonal matrices W_{αβ} = H_α H_βᵀ/4 | the same | rational orthogonal matrices with denominator m | PM1, PM9 | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G4 | Tournament with A Aᵀ ≡ I (mod 2) | the same | the Paley tournament on 19 points satisfies it | PM9 | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G5 | Congruences modulo 8 for triples of rows | the same | consistent | PM9 | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G6 | Non-negativity of the three-row types | the same | no contradiction found by hand | PM9 | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G7 | Group-developed matrices | restrict automorphisms | not examined by us; a theorem announced by Akiyama, Suetake and Tanaka (no automorphism of order 5) would exclude them | not tried | — | [gh20-ea4](notes/gh20-ea4.md) |
| G8 | Lifting three rows to Z₂² × Z₅ | obstruction to the plane | all 784 three-row types lift | no obstruction | < 3 % | [gh20-ea4](notes/gh20-ea4.md) |
| G9 | F₅-ranks of (C, ℓ)-transitive planes of order 20 | contradiction by characters | the ranks follow from the p-adic identity M M* = nI | PM1 | — | [gh20-ea4](notes/gh20-ea4.md) |

## How far it got

### GH(20; EA(4))

*Tried.* A (C, ℓ)-transitive plane of order 20 has elation group Z₂² × Z₅ or D₂₀ (Drake 1979 removes the others), and both give a GH(20; EA(4)) (three Hadamard matrices of order 20 with entrywise product J), whose existence is open in the sources read. Non-existence of GH(20; EA(4)) would remove both cases.
*How far.* Invariants for every odd m (integer matrices W with W Wᵀ = m²I, a composition law, 3-row types, a tournament with A Aᵀ ≡ I mod 2, congruences mod 8). All 784 three-row types of a GH(20; EA(4)) lift to Z₂² × Z₅. Searches reached 10 rows of 20.
*Stopped.* Every statement valid for all odd m is satisfied by the existing GH(12; EA(4)) (PM9); three rows lift always. Estimate below 3 %; the symmetric order-20 line was then closed.
*Restart if* a four-row obstruction to the lifting is found, or a classification of pairs (H₁, H₂) of order 20 is undertaken. → [notes/gh20-ea4.md](notes/gh20-ea4.md)

## Literature

Only what the records mark as read in the primary text is listed as read.

**Read (full text or the parts stated).** Lam, Thiel, Swiercz 1989 (order 10). Lam, *The search for a finite projective plane of order 10*, Amer. Math. Monthly (HTML version). Akiyama, Suetake, Tanaka, RIMS Kôkyûroku 1687 (2010). Drake 1979.

**Not read (abstract only, through a secondary source, or from memory).** Ryser 1952 and Hall–Ryser 1954 (through Johnsen; the originals were not obtained, so nothing here depends on their exact statements). Lampio 2015 (dissertation; through a catalogue, not obtained). Harada–Lam–Tonchev 2005. de Launey, Handbook of Combinatorial Designs V.5.

## Files

* `notes/`: the notes linked above.
* `code/`: small check programs and recorded outputs; see [code/README.md](code/README.md).
* The same kind of record in other repositories: [nets, the rank conjecture, integral lattices and invariants](https://github.com/yudaikobayashi/projective-planes-moorhouse-rank-conjecture/tree/main/approaches-that-did-not-work); [orders 12 and 10, counts of configurations, even order](https://github.com/yudaikobayashi/projective-plane-order-12-additive-loop-not-group/tree/main/approaches-that-did-not-work); [order 18](https://github.com/yudaikobayashi/projective-plane-order-18-collineation-constraints/tree/master/approaches-that-did-not-work); order 11: [§7 here](https://github.com/yudaikobayashi/projective-plane-order-11-collineations#7-approaches-that-did-not-work) and [§8 here](https://github.com/yudaikobayashi/projective-plane-order-11-group-triangle-net#8-approaches-that-did-not-work).
* Licence: text CC BY 4.0, code MIT (`code/LICENSE`).
