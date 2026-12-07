# GDS1 stage 1: record check (quotes verbatim at 79a559306e; checked by `gds1_symbolic.py`, 13 / 13)

## What G0 is on the record

- ARA3's gate table (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md`, last changed
  27126ce5b1): G0 FAILS because "form B is the action (rules 1-4) plus two rules put in by hand (rules 5, 6)".
  G0a (the law's action) PASSES; G0b FAILS: "rule 6's layout is drawn: the clock's own flow delivers 1-7 % (2-12 % when
  seeded) of the charge the law's halo needs".
- RTS1 (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md`, 8bd954ed5c):
  "**So G0 reads FAILS.** The law's action (rules 1-4) PASSES on its own".
- The fold is X14's, not G0's (`rebuild_2026_10_22/X14_caustic_completion/README.md`): "**(i) CAUSTICS GENERIC (shown
  analytically).**"; the planar sheet "folds at **τ_f = w/(KΣ_b)**, half the turnaround time, for every w and Σ_b";
  spherical shells (F4b): "Collapse comes within t_ff, or earlier, where the flux cap drives the inward force to −∞."
  RTS1 limit 1: "Folds are unchanged by the blend."
- The saturation is X14's flux cap: "inverts to 𝒰(y) = a₀y/(a₀ − |y|), with a **flux cap |y| < a₀** (F1a)", and
  "A new structural fact for the PN system: the hold flux is capped, |K P| < a₀." It is the pole of RTS1's
  "W(p)  = (a0^2 / K) [ -p/a0 - ln(1 - p/a0) ]" at p = K|P| = a0.

## Premises of the task, graded

| premise | word | why |
|---|---|---|
| P-a "G0 failed: 1+1D spherical collapse folds or saturates" | **OVERSTATED** | G0's FAIL is rules 5 and 6 (G0b), not a collapse run. Folds (X14 F2-F4, CAUSTICS GENERIC) and the flux cap (F1a, F4b) are on the record, as X14's analytic results, and they bear on G0b through rule 6, but no record row grades G0 on a 1+1D collapse. |
| P-b "the failed R_Phi^2 amplitude multiplier on L_kh" | **NOT FOUND** | 0 files at the pin outside FPP1 / neon_push; FPP1 already says: "No record file uses these phrases (\"A^mu only\", \"R_Phi^2\", \"L_kh\", \"smooth Cartesian U(1) polynomials\") as a kill." Form B's clock has no L_kh (no lambda_kh k^2 term): its scalar is a Jordan pair with omega = 0 on Minkowski at mu_K = 0 (X14B). |
| P-c "with J'(u) = u/(1+u), \|P\| < 4 a0 still exists" | **OVERSTATED** (number NOT FOUND) | The cap exists, but it is \|K P\| < a0 (X14 F1a; W's pole), not 4 a0; 0 files at the pin carry "\|P\| < 4 a0". |

## The equations the term is added to

Covariant: RTS1 E1-E5 (section 3 of the specification), with the clock's expansion theta = nabla_m n^m. The linear
system actually graded is the record's planar PN Lagrangian (X3, copied in X14 and X14B):

    L1 = -phi_z^2/(2K) - rho_m phi + P Xi_z - W(K P) - (gamma_L/2) F(P_z) + mu_K^2 Xi^2/(2K),   Xi = phi - sigma_t + sigma_z^2/2

with theta = -sigma_zz at first order (X14B). Neon's term's PN representative is -(D/(2K)) sigma_zzz^2, D = 2 K xi^2 =
(c l_xi)^2. X14's class C1 is the same with one k^2 fewer: -(B/(2K)) sigma_zz^2.
