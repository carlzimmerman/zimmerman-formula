# H2N5 RESULT: the chain certificate of G8b (H2)

## Word, each footing

- **Canonical: G8b CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED.**
- **Alt: G8b CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED.**
- **CONTINUUM STEP: CERTIFIED UNDER NAMED HYPOTHESES (H-W, H-R, H-T below).** The inverse-monotonicity step and the
  chain to V >= c0 are proved in Lean for bounded operators on Hilbert spaces. The three hypotheses carry the PDE
  analysis: the Sobolev form domain, the representation theorem, and turning pointwise H >= K into an operator bound.
  Mathlib cannot discharge them as it stands. It has no Sobolev spaces on bounded domains with boundary conditions, no
  Poincare inequality, no closed quadratic forms or representation theorem, no Friedrichs extension, and no functional
  calculus for unbounded self-adjoint operators.

This lane changes no gate word and adopts nothing. G8b keeps the owner's word (PASSES, with limits; decision
2026-12-04, D3). Criteria `FROZEN_CRITERIA.md` (bc824056cc); departures D1-D5 in `DEPARTURES.md`; sources pinned to
origin/main 5c27df068b. kappa = 1/2 and 5.41 FITTED. Footings never pooled: the Lean theorems hold for any K > 0 and
any background, and the code link was run and graded separately per footing. Rule 6 and P9 stay ADOPTED.

## Gap 3: the chain theorem (Lean, discretised)

`H2N5.lean` (sha256 3dcb5113b2f50f6714f438a7064b8cf2e6ff63f4b15d1b49cfb001fdb114994e) compiles in
`fable_independent_2026/lean_2026` (project unchanged) with exit 0 and no warnings. It has no `sorry` and no `axiom`.
`#print axioms` lists only propext, Classical.choice and Quot.sound for all 7 main theorems (`H2N5_compile.txt`).

- **Copied, byte-checked.** `h2n5_audit.py` checked 10 copied declarations, each equal byte for byte to its block
  (docstring through last proof line) in the pinned file. From H2N4.lean: Ta_MT, Ta_ML, Tb_congr, inv_smul_mat,
  Tc_inv_antitone, Td_assembly, Td_floor, Td_diag_instance. From H2N2.lean: T1_plain, T2_weighted.
- **`C1_chain`** (the discretised statement of the gate). Hypotheses:
  - K > 0;
  - D (faces x cells) with injective action;
  - F and Ai positive definite, with K^-1 F - Ai PSD (the discrete H >= K);
  - any S (the code's volume scaling W^(1/2));
  - G = diag(g) with g_i >= c0 > 0.

  With A = D^T Ai D, L = D^T F D and V = S^T (A^-1 - K L^-1) S + G, it proves:
  1. V - G is PSD;
  2. 1 * sum g_i u_i^2 <= u.V u (H2N2's T2);
  3. c0 sum u_i^2 <= u.V u (H2N2's T1);
  4. u.V u > 0 for u != 0.

  H2N2's hypothesis `hQ : 0 <= Q` is not assumed. It is obtained inside the proof from H2N4's `Td_assembly` (part 1:
  A^-1 - K L^-1 PSD), carried through the congruence by S.
- **`C2_chain_from_Y`.** The same four conclusions, starting from |Y_f| < 1 on every row, with:
  - F = diag(w_f), w_f > 0;
  - Ai = diag(w_f / (K M_f));
  - M_f = 1/(1 - |Y_f|)^2 on radial faces and 1/(1 - |Y_f|) on angular rows.

  The proof goes through Ta_ML / Ta_MT, Td_diag_instance and C1.
- **`code_weight_L` / `code_weight_T`.** w/(K M_L) = w (1 - |Y|)^2 / K and w/(K M_T) = w (1 - |Y|) / K: the
  coefficients (1 - Yf)^2 and 1 - Yc of H2N3's code (K = 1).
- **Mutants.** `h2n5_audit.py` built each mutant by one exact string replacement. Each fails with exit 1 and an error
  inside the mutated theorem:
  - M1: C1 with H >= K reversed (Ai - K^-1 F PSD). Error at line 196, an application type mismatch at `Td_assembly`.
  - M2: C1 with g_i >= c0 dropped. Error at line 213, unknown identifier `hg`.
  - M3: Cont_inverse_step with T <= K^-1 reversed. Error at line 294, a type mismatch.

These theorems are about finite real matrices, the discretised operators. They say nothing about the continuum
operators on their own.

## Gap 2: the code link (numerical, exact rationals)

`h2n5_codelink.py` imports H2N3's `h2n3_check.py` read-only, after checking that its bytes equal the pinned blob. It
uses H2N3's own `profiles`, `stiff` and `fpp` to assemble the code's L and A (mode "true"). It covers all 60 cases H2N3
ran: l = 1, 2, 3, 4, 8; nd = 16, 32, 64; B4 and B5; canonical and alt. For each case it builds D, F and Ai itself,
taking the code's float coefficients as exact rationals. The background sha256 matched in every case. The run took
4.5 s on one process, peak 167 MB.

| line | canonical B4 | canonical B5 | alt B4 | alt B5 |
|---|---|---|---|---|
| (i) max rel \|A_code - D^T Ai D\| | 1.20e-16 | 1.81e-16 | 1.37e-16 | 1.63e-16 |
| (i) max rel \|L_code - D^T F D\| | 8.2e-17 | 9.8e-17 | 8.2e-17 | 9.8e-17 |
| (i) outside band / bitwise symmetric / exact LDL PD (A and L) | 0 / yes / yes | 0 / yes / yes | 0 / yes / yes | 0 / yes / yes |
| (ii) radial block of D unit upper triangular (det 1) | yes (min sv of D 1.0000083) | yes | yes | yes |
| (iii) 0 < Ai_ff <= K^-1 F_ff, all rows (largest Ai/F) | yes (0.99999982) | yes (0.99960) | yes (0.99999984) | yes (0.99965) |
| (iv) max \|Y\|, face and cell values used (raw nodes) | 3.163e-6 (3.163e-6) | 0.90155 (0.90157) | 2.411e-6 (2.411e-6) | 0.88528 (0.88529) |
| (v) min g_i vs c0 (Lean rational / quoted) | 3.149e-12 vs 2.724e-12 / 2.727e-12 | 7.873e-7 vs 6.803e-7 / 6.817e-7 | 6.572e-13 vs 5.688e-13 / 5.691e-13 | 1.643e-7 vs 1.422e-7 / 1.423e-7 |
| TW1 (one face H = K/2): (iii) fails | 15 / 15 | 15 / 15 | 15 / 15 | 15 / 15 |
| TW1, information: least eigenvalue of S(A^-1 - L^-1)S | -1.49 | -4974 | -1.49 | -5117 |
| TW2 (one entry x (1 + 1e-6)): (i) fails | 15 / 15 (rel 2.0e-7 to 3.2e-7) | 15 / 15 | 15 / 15 | 15 / 15 |
| line word | PASS | PASS | PASS | PASS |

What this links:
- The code's matrices are D^T Ai D and D^T F D for an explicit integer D, to rounding. D has one row per interior
  radial face (e_{k-1} - e_k), one Dirichlet outer-face row e_{n-1}, and one angular row per cell; the inner face is
  Neumann and has no row.
- The weights are positive.
- The discrete H >= K holds exactly in the code's own coefficients.
- |Y| < 1 on every value the code uses.
- g_i >= c0 for the c0 the record quotes.
- The code's V2 = Wh (A^-1 - L^-1) Wh + diag(G) is C1's V with S = diag(Wh), K = 1 and g = G.

The Lean theorem applies to the exact rational matrices. The code's floating-point A and L differ from them by at most
1.8e-16 relative per entry, and H2N3's eigenvalue computations in floating point remain numerical (not certified).

Information: the code's `Dm` agrees with L - A to 7.7e-10 relative on B4 and 3.4e-13 on B5. Dm is the better of the
two, because L - A cancels when |Y| ~ 1e-6.
TW1 also shows, as information, that a single face with H = K/2 already makes S(A^-1 - L^-1)S indefinite in every case.

## Gap 1: the continuum step

**Found in Mathlib** (`.lake/packages/mathlib`, commit 85e3a25e00):
- `LinearPMap` (unbounded operators) with adjoint, `IsSelfAdjoint` and closedness (`Analysis/InnerProductSpace/LinearPMap.lean`,
  `Topology/Algebra/Module/LinearPMap.lean`).
- The Loewner order on bounded operators, `ContinuousLinearMap.IsPositive`, `le_def`, `IsPositive.conj_adjoint`
  (`Analysis/InnerProductSpace/Positive.lean`), and `StarOrderedRing (H →L[ℂ] H)` (`StarOrder.lean`, ℂ only).
- `CStarAlgebra.inv_le_inv` and `CStarAlgebra.ringInverse_le_ringInverse` (`Analysis/CStarAlgebra/ContinuousFunctionalCalculus/Order.lean`).
- Lax-Milgram for coercive bounded forms on real Hilbert spaces (`LaxMilgram.lean`).
- Sobolev (Bessel potential) spaces on the whole of a finite-dimensional space via the Fourier transform
  (`Analysis/Distribution/Sobolev.lean`).
- The Gagliardo-Nirenberg-Sobolev inequality, compact operators and the Fredholm alternative.

**Not found** (no hits): Friedrichs extension; closed or closable semibounded quadratic forms and Kato's representation
theorems; the form-sense order on unbounded operators; functional calculus (square roots, inverses) for unbounded
self-adjoint `LinearPMap`; Sobolev spaces H^1 on a bounded domain with a Dirichlet part of the boundary; the Poincare
inequality on such domains; Rellich compactness; Weyl's theorem on essential spectra.

**What is proved** (complex Hilbert spaces E, the L2 space, and W, the form domain with the L-form inner product; D3):
- `Cont_weak`: v = T^-1 J* u satisfies <T v, w>_W = <u, J w>_E for all w, and J* u satisfies <J* u, w>_W = <u, J w>_E.
  These are the weak formulations of A_H v = u and L v = u.
- `Cont_inverse_step`: if T is invertible and 0 <= T <= K^-1 on W, then K (J J*) <= J T^-1 J* on E (Loewner order).
  This is Kato's inverse monotonicity in bounded form; the proof uses `ringInverse_le_ringInverse`.
- `Cont_chain`: for G >= c0, the operator V = J T^-1 J* - K J J* + G satisfies G <= V and c0 <= V.

**Named hypotheses** (ASSUMED; Mathlib cannot discharge them):
- **H-W (form domain).** W is H^1 of the graded domain (B4: [1e-2, 1e4] L*, B5: [1, 1e6] L*), with the regular or
  Neumann inner face and the Dirichlet outer face. Its inner product is q_L(psi, phi) = int grad psi . grad phi. J is
  the inclusion W -> L2, bounded by the Poincare inequality. Mathlib has neither this space nor that inequality.
- **H-R (representation).** The self-adjoint A_H = -div H^-1 grad and L = -Laplacian of DERIVATION.md have inverses
  A_H^-1 = J T^-1 J* and L^-1 = J J*, where <T psi, phi>_W = int grad psi . H^-1 grad phi. This is Kato's first
  representation theorem, or equivalently uniqueness of weak solutions. `Cont_weak` proves the weak equations; that
  the physical operators are these weak-solution maps is assumed. Mathlib has no closed forms and no Friedrichs
  extension.
- **H-T (operator bounds from pointwise bounds).** Pointwise H >= K gives T <= K^-1, by integrating the matrix
  inequality H^-1 <= K^-1 under the gradient. |Y| <= Ymax < 1 (H bounded above) gives T >= delta > 0, so T is
  invertible (equal form domains). The integration is elementary, but Lean cannot state it here without H-W. The
  numerical inputs are checked: max |Y| 0.9016 / 0.8853 < 1 on B5 and 3.2e-6 / 2.4e-6 on B4 (canonical / alt).

**Where it stops.** The step from forms to inverses, which H2N4 named "Kato-type monotonicity", is now a Lean lemma
for bounded operators. What remains outside Lean is building the continuum operators themselves, that is H-W and H-R,
and integrating the pointwise bound, H-T. On an unbounded domain L^-1 is unbounded, J is not bounded below, and V >= G
holds only as a form inequality on a core (H2N3 S6). Nothing here covers that case, consistent with L1.

## What this does not certify

- The continuum statement without H-W, H-R, H-T.
- The elimination D1 (Woodbury, boundary terms), the compactness / Weyl sharpness D7, I3 on pieces 2-4 of the blend,
  the P9 operator form (Te_jeans' hypothesis), and the convergence of the discretisation to the continuum.
- Floating-point eigenvalues of H2N3 (numerical).
- GTL3's item 3 recompiles H2N4.lean itself unchanged at an origin commit. This lane recompiled the 8 copied H2N4
  declarations inside H2N5.lean, not H2N4.lean and H2N4_MUTATE.lean as files.

## Limits that travel with G8b's word (H2N3 REVIEW.md, unchanged by this lane)

- L1: the positive floor holds on the bounded graded domains only. c falls as R^-8 beyond them.
- L2: the Theta-weighted norm was chosen after numbers were seen. The word does not need it.
- L3: the P9 word rests on the mu_K = 0 operator bound, H2N1's pointwise P9 lines and the positive principal
  coefficient. No operator-level line at P9 is graded, and the Jeans branch is outside G8 (decision D2).
- L4: Minkowski is degenerate (zero gradient energy), not positive.
- L5: linear test only. The nonlinear crossing of a non-spherical switch surface is untested.

## Files

`FROZEN_CRITERIA.md` (bc824056cc); `DEPARTURES.md`; `H2N5.lean`, `H2N5_compile.txt`; `H2N5_MUTATE_M{1,2,3}.lean` and
`_compile.txt`; `h2n5_sources.py`, `h2n5_build_lean.py`, `h2n5_audit.py` (`.out`, `.json`); `h2n5_codelink.py`
(`.out`, `.json`, `.err` = time / memory); `LEDGER.md`.
