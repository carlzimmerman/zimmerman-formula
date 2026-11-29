# HRE2 INVENTORY (written before FROZEN_CRITERIA.md and before any script or number of this lane)

Lane: HRE2, "the falling edge: does a truncated held halo collapse, or can infall hold its edge up?"
Scratch lane, untracked; no commit, no push, no download, no edit of an existing file. PMX1 is not touched.
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 FITTED; not theory closed.

Read (read-only) before freezing:
- closure_2026_11_22/HRE1_held_region_edge/: RESULT.md, hre1_derive.py, hre1_numbers.py, FROZEN_CRITERIA.md (head),
  AMENDMENTS.md. Used: E1(b) gate G = (sqrt W(P_X) + N/sqrt(2m))^2; E1(c) static slaving; T-B skin fall
  (0.6-1.3 Myr); skin forces F1-F6; RRG1 cells.
- closure_2026_11_22/MDF1_mass_defect_payment/RESULT.md: edge tension = W(P_X) per unit area, Pi_W 0.44-0.48; the
  momentum part is unreacted in reading (O); recoil reading kicks the edge charge inward 4-34 v_f.
- closure_2026_11_21/ACT2_candidate_action_term/RESULT.md (head): L_ACT2, skin (div P = -Q_k, dust part +Q_k, N
  unchanged), energy conserved between switch events, switch work W_sw.
- closure_2026_11_21/GLR1_held_charge_gas_loss_response/: RESULT.md, glr1_shells.py (held shells: push from the
  enclosed held charge, A = s/(1-s), conservative; E_W functional with the exterior tail Q/r^2; interpenetrating
  re-sorted shells; first crossing = a caustic of the clock flow where ACT2 fixes nothing).
- closure_2026_11_22/STP1_stopping_term/: RESULT.md (head), stp1_shells.py, AMENDMENTS.md (A1-A4: the dust stage of
  the self-similar cycloid infall fails KA-C; energy gain through the centre). The exact discrete push
  r^2 (w(s_a) - w(s_b))/dq (derivative of E_W) is taken from here; the dust stage is NOT reused.
- closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json (rows z = 0, k = 2 / 3, log M_b 9.4 / 10.45 / 11.5,
  both footings): x_k, x_ta, X_s, C_R_k (read in the inventory step only to list cells: x_k = 7.7-24.1).
- closure_2026_11_10/THEORY_ASSEMBLED_2026-11-10.md rule 5 line (grep only).
- Not read: SHK4, RAD1 Part 0, CLA2 beyond the caller's one-line summaries (SHK4: held charge without outlet falls and
  rings; RAD1 Part 0; CLA2 supply). Disclosed.

Code plan: one new script hre2_shells.py (spherical Lagrangian held shells; the discrete push and energy functional
are copied from STP1/GLR1 and modified here), one derivation script hre2_derive.py (sympy: the truncated functional's
edge force equals E1(b)'s gate at N = 0; snowplow / peel speed), one summary script hre2_grade.py.
Compute: CPU, nice -n 19, <= 4 processes, < 1 GB each, deterministic (step caps and simulated-time caps only).
