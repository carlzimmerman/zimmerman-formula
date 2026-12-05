# H2N5 LEDGER: G8b (H2), link by link

Each link is marked CERTIFIED (proved in Lean, `H2N5.lean`, audit PASS, mutant biting where listed), CHECKED (checked
numerically by `h2n5_codelink.py` with its twin) or ASSUMED (a named hypothesis). Canonical and alt are graded
separately; the Lean links hold for any K > 0 and any background, so they apply to each footing separately.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

| # | link | canonical | alt | where |
|---|---|---|---|---|
| 1 | \|Y\| < 1 on every face and cell value the code uses | CHECKED (max 3.2e-6 B4, 0.9016 B5) | CHECKED (max 2.4e-6 B4, 0.8853 B5) | codelink (iv) |
| 2 | \|Y\| < 1 => M_L, M_T >= 1 | CERTIFIED | CERTIFIED | H2N4.Ta_ML / Ta_MT (copied, byte-equal) |
| 3 | M >= 1 => Ai = diag(w/(K M)) PD, Ai <= K^-1 F | CERTIFIED | CERTIFIED | H2N4.Td_diag_instance; C2_chain_from_Y |
| 4 | code's coefficients (1-Yf)^2, 1-Yc equal w/(K M) at K = 1 | CERTIFIED | CERTIFIED | code_weight_L / code_weight_T |
| 5 | discrete H >= K in the code's own numbers (0 < Ai_ff <= F_ff) | CHECKED, TW1 bites 30/30 | CHECKED, TW1 bites 30/30 | codelink (iii) |
| 6 | code's A = D^T Ai D, L = D^T F D, symmetric, PD | CHECKED (1.8e-16 rel; exact LDL), TW2 bites 30/30 | CHECKED (1.6e-16 rel; exact LDL), TW2 bites 30/30 | codelink (i) |
| 7 | D injective (Dirichlet outer face) | CHECKED (exact: unit triangular radial block) | CHECKED | codelink (ii) |
| 8 | Ai <= K^-1 F, D injective => A^-1 - K L^-1 PSD (discrete) | CERTIFIED | CERTIFIED | H2N4.Td_assembly (copied) |
| 9 | hQ of H2N2 discharged; V - G PSD; u.Gu <= u.Vu; c0\|u\|^2 <= u.Vu; u.Vu > 0 | CERTIFIED (M1, M2 bite) | CERTIFIED (M1, M2 bite) | C1_chain via H2N2.T1_plain / T2_weighted |
| 10 | g_i >= c0 on every cell, c0 = H2N2's Lean rational and H2N3's quoted value | CHECKED (min 3.149e-12 / 7.873e-7 vs 2.727e-12 / 6.817e-7) | CHECKED (min 6.572e-13 / 1.643e-7 vs 5.691e-13 / 1.423e-7) | codelink (v) |
| 11 | form inequality 0 <= T <= K^-1, T invertible => K L^-1 <= A_H^-1 (bounded-operator form) | CERTIFIED (M3 bites) | CERTIFIED (M3 bites) | Cont_inverse_step |
| 12 | => V >= G and V >= c0 at operator level | CERTIFIED | CERTIFIED | Cont_chain |
| 13 | weak-solution equations for J T^-1 J* and J J* | CERTIFIED | CERTIFIED | Cont_weak |
| 14 | H-W: H^1 form domain of the graded domain, Dirichlet outer face, Poincare (J bounded) | ASSUMED | ASSUMED | not in Mathlib |
| 15 | H-R: physical A_H^-1, L^-1 equal J T^-1 J*, J J* (representation theorem) | ASSUMED | ASSUMED | not in Mathlib |
| 16 | H-T: pointwise H >= K and \|Y\| <= Ymax < 1 integrate to 0 < delta <= T <= K^-1 | ASSUMED (numerical inputs = link 1) | ASSUMED (numerical inputs = link 1) | needs H-W |
| 17 | discretisation converges to the continuum operator | not covered | not covered | |
| 18 | D1 elimination, D7 sharpness, I3 on blend pieces 2-4, P9 operator form | not covered (unchanged) | not covered (unchanged) | H2N2 / H2N4 lists |

**Word:**
- Canonical: G8b CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED.
- Alt: G8b CHAIN CERTIFIED (DISCRETISED), CODE LINK CHECKED.
- CONTINUUM STEP: CERTIFIED UNDER NAMED HYPOTHESES (H-W, H-R, H-T). Mathlib, as pinned, cannot discharge them.

**Limits L1-L5 (H2N3 REVIEW.md) travel with G8b's word:**
- L1: floor on the bounded graded domains only.
- L2: the weighted norm was chosen after numbers were seen, and is not needed.
- L3: the P9 word rests on the mu_K = 0 bound, the pointwise P9 lines and the principal symbol.
- L4: Minkowski is degenerate.
- L5: linear only.

The gate word itself (PASSES, with limits) is the owner's decision 2026-12-04 D3 and is not changed here.
