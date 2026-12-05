# H2N4 RESULT: the operator step of G8b (H2) in Lean

## Word (operator step only): **CERTIFIED (FINITE-DIMENSIONAL)**

T-a, T-b, T-c and T-d compile in `fable_independent_2026/lean_2026` (Lean 4.34.0-rc2, Mathlib as pinned, project not
edited) with no `sorry` and no new `axiom`; `#print axioms` lists only propext, Classical.choice and Quot.sound for
every theorem. The mutant file fails (exit 1) with an error in each of its 5 mutated theorems, and the two compiled
counter-instances hold. T-e (the Jeans floor) is also proved.

The word is about the finite-dimensional statement: real matrices of any size, a discrete gradient D with injective
action, face weights and a discrete H^-1. **The continuum statement is not certified** (see "Not certified").
This lane changes no word in any gate table and adopts nothing. Criteria `FROZEN_CRITERIA.md` (3ad30f265d);
departures D1-D5 in `DEPARTURES.md`. kappa = 1/2 and 5.41 FITTED. Footings never pooled (the lemmas hold for any
K > 0 and any background, so they apply to canonical and alt separately; nothing here is footing-specific).
Rule 6 and P9 stay ADOPTED.

## The gap H2N3 found (S1)

`H2N2.lean` T1 / T2 assume `hQ : 0 <= Q` with m Q = <u, (A_H^-1 - K L^-1) u>. Here the lemma `Td_assembly` is proved in Lean; it
states, for the discretised operators, that A^-1 - K L^-1 is positive semidefinite from H >= K, so that hypothesis is now a
theorem in the finite-dimensional setting. In the continuum it is still assumed.

## Targets

Files: `H2N4.lean` (sha256 c0ff46875f289176163fff13b1be4e2ac1a9daa1caa6b7f4ec57df65087800f5, output
`H2N4_compile.txt`, exit 0), `H2N4_MUTATE.lean` (sha256 3eb54818f803d37fd0445442634aadd9613345cf8f110d1a2917eb2107e0ac4c,
output `H2N4_MUTATE_compile.txt`, exit 1). Notation: `Mᴴ` is the conjugate transpose, equal to the transpose over ℝ;
"P PSD" is `P.PosSemidef` (Hermitian and x^T P x >= 0 for all x); "P PD" is `P.PosDef`.

| target | Lean statement (name: hypotheses ==> conclusion) | Mathlib rests on | setting | compiled |
|---|---|---|---|---|
| T-a | `Ta_MT`: \|Y\| < 1 ==> 1 <= 1/(1 - \|Y\|). `Ta_ML`: \|Y\| < 1 ==> 1 <= 1/(1 - \|Y\|)^2. `Ta_diag`: K > 0, all M_i >= 1 ==> diag(K M_i) - K•1 PSD (any finite index). `Ta_H`: K > 0, \|Y\| < 1 ==> diag(K M_L, K M_T, K M_T) - K•1 PSD. `Ta_rotated`: H - K•1 PSD, Rᴴ R = 1 ==> Rᴴ H R - K•1 PSD | `le_div_iff₀`, `PosSemidef.diagonal`, `PosSemidef.conjTranspose_mul_mul_same` | scalar; 3x3 / any n real | yes |
| T-b | `Tb_congr`: Q - P PSD ==> Dᴴ Q D - Dᴴ P D PSD, D rectangular m x n. `Tb_H`: K > 0, H PD, H - K•1 PSD ==> K⁻¹•(Dᴴ D) - Dᴴ H⁻¹ D PSD | `PosSemidef.conjTranspose_mul_mul_same`; T-c below | real, any finite sizes | yes |
| T-c (real) | `Tc_inv_antitone`: A PD, B PD, B - A PSD ==> A⁻¹ - B⁻¹ PSD. Proof: A⁻¹ - B⁻¹ = Cᴴ A C + (B⁻¹)ᴴ (B - A) B⁻¹, C = A⁻¹ - B⁻¹ | `PosDef.isUnit`, `isUnit_iff_isUnit_det`, `nonsing_inv_mul`, `mul_nonsing_inv`, `IsHermitian.inv`, `PosSemidef.add`, `noncomm_ring` | real, any n | yes |
| T-c (complex) | `Tc_mathlib_complex`: A PD, A <= B (Loewner) ==> B⁻¹ <= A⁻¹ | **`CStarAlgebra.ringInverse_le_ringInverse`** (Mathlib `Analysis/CStarAlgebra/ContinuousFunctionalCalculus/Order.lean`, unital C*-algebras; on `Matrix n n ℂ` through the scoped instances `MatrixOrder` and `Matrix.Norms.L2Operator`), `Matrix.isStrictlyPositive_iff_posDef`, `Matrix.nonsing_inv_eq_ringInverse` | complex, any n | yes |
| T-d | `Td_assembly`: K > 0, D : faces x cells with `Function.Injective D.mulVec`, F PD, Ai PD, K⁻¹•F - Ai PSD, G PSD ==> (i) (Dᴴ Ai D)⁻¹ - K•(Dᴴ F D)⁻¹ PSD; (ii) V - G PSD; (iii) V PSD; (iv) ∀ u, u⬝(G u) <= u⬝(V u); V = (Dᴴ Ai D)⁻¹ - K•(Dᴴ F D)⁻¹ + G. `Td_scaled`: same with V = Sᴴ (A⁻¹ - K L⁻¹) S + G for any S (the volume scaling). `Td_floor`: G = diag(g), g_i >= c0 >= 0 ==> c0 (u⬝u) <= u⬝(V u). `Td_diag_instance`: K > 0, w_f > 0, M_f >= 1 ==> diag(w/(K M)) PD and K⁻¹•diag(w) - diag(w/(K M)) PSD | `PosDef.conjTranspose_mul_mul_same`, `PosDef.smul`, `PosDef.diagonal`, `PosSemidef.dotProduct_mulVec_nonneg`; T-b, T-c (real) | real, any finite sizes | yes |
| T-e | `Te_scalar`: K >= 0, b > 0, l <= rho b, -K l <= a ==> -K rho <= a/b. `Te_jeans`: K >= 0, rho > 0, A, L PD, rho•L - A PSD, x != 0, -K x⬝(L⁻¹x) <= x⬝(V9 x) ==> -K rho <= x⬝(V9 x) / x⬝(A⁻¹x) | `PosDef.inv`, `PosDef.dotProduct_mulVec_pos`; T-c (real) | real, any n | yes |

The chain T-a -> T-d: `Ta_MT` / `Ta_ML` give M >= 1 wherever |Y| < 1; `Td_diag_instance` turns M >= 1 into the T-d
hypothesis Ai <= K⁻¹ F for a per-face diagonal discretisation (Ai = diag(w_f / (K M_f)), F = diag(w_f)); `Td_assembly`
gives V >= G. My reading of H2N3's finite-volume code (`h2n3_check.py`, function `stiff`, lines 108-117, and `case`,
lines 124-151; Yf, Yc are |Y| interpolated, lines 96-98) is that its A and L are of exactly this form (radial face terms with coefficient (1 - Y_f)^2 = 1/M_L,
angular cell terms with (1 - Y_c) = 1/M_T, the Dirichlet outer face as a one-sided face, K = 1). Lean does not check
that reading: no theorem here is about that code.

`Te_jeans` takes x^T V9 x >= -K x^T L^-1 x as a hypothesis; that is H2N2's D5 step (V9 + K L^-1 >= G K/(K + G mu^2)
>= 0), whose scalar core is H2N2's T4 and whose operator form is not proved here.

## Mutants and twins

| mutant / twin | what changed | result |
|---|---|---|
| `M_Tc_drop` | T-c, hypothesis B - A PSD dropped, proof unchanged | error: unknown identifier `hAB...` (exit 1) |
| `M_Tc_rev` | T-c, hypothesis reversed to A - B PSD, proof unchanged | error: heartbeat timeout in `whnf` (D5) |
| `M_Td_rev` | T-d, K⁻¹F - Ai PSD reversed to Ai - K⁻¹F PSD (H <= K), proof unchanged | error: application type mismatch at `Tb_congr` |
| `M_Ta_MT_drop` | T-a, \|Y\| < 1 dropped | error: linarith failed |
| `M_Ta_ML_drop` | T-a, \|Y\| < 1 dropped | error: linarith failed |
| `Td_twin` (compiled) | 1 cell, D = F = 1, K = 1, H = K/2 so Ai = 2: the reversed hypothesis holds, the frozen one fails, and A⁻¹ - K L⁻¹ = -1/2 is not PSD. Same instance is the T-c twin (A = 2, B = 1) | holds |
| `Ta_twin` (compiled) | Y = 2: 1/(1 - \|2\|) = -1 < 1 | holds |

## Not certified

- **The continuum step.** No theorem here is about unbounded operators on L2(Omega). The continuum statement needs:
  A_H and L self-adjoint and strictly positive with the same form domain (H^1 with regular / Neumann inner face and
  Dirichlet outer face), H bounded and bounded below on the closed domain (|Y| <= Ymax < 1), and the form version of
  inverse monotonicity (Kato, Perturbation Theory, VI section 2.6, as H2N3 S6 states it). Mathlib v4.34.0-rc2 has
  `CStarAlgebra.inv_le_inv` for bounded operators (a C*-algebra), so a bounded-operator version on a Hilbert space
  would be within reach, but A_H and L themselves are unbounded; Lean here states none of this. On an unbounded
  domain the step holds only as a form inequality on a core (H2N3 S6), and nothing here touches that case.
- That the discretisation converges to the continuum operator, or that a given code assembles A as D^T Ai D.
- The elimination D1 (Woodbury, no boundary terms), the compactness / Weyl sharpness argument D7, I3 (Theta >= 0) on
  pieces 2-4 of the blend, and |Y| < 1 on any background (H2N3 checked it numerically: max |Y| 3.16e-6 / 2.41e-6 on B4,
  0.902 / 0.885 on B5, canonical / alt).
- The operator form of D5 used as a hypothesis in `Te_jeans`.

## Files

- `FROZEN_CRITERIA.md` (3ad30f265d), `DEPARTURES.md` (D1-D5).
- `H2N4.lean`, `H2N4_compile.txt`; `H2N4_MUTATE.lean`, `H2N4_MUTATE_compile.txt` (each output starts with the sha256 of
  the file compiled).
- `RESPONSE_TO_H2N3.md`.
