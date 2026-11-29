# MSE1 INVENTORY (written before FROZEN_CRITERIA.md and before any script or number of this lane)

Lane: MSE1, "a multi-stream held edge": can the momentum flux of streams CONVERTING at the edge balance the edge
tension W(P_X) in a STATIONARY (not static) state near R_k?
Scratch lane, untracked; no commit, no push, no download, no edit of an existing file (scripts copied here and
modified). CPU only, nice -n 19, <= 4 processes, < 1 GB each, < 2 h wall, deterministic. KRR1 runs in parallel and is
not touched. Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 FITTED; not theory closed.

Read (read-only) before freezing:
- closure_2026_11_24/NOGO1_counted_once_halo_no_go/THEOREM.md (sections 1-4 head): H12 scope = single-stream static
  edge; C1 (no bounded static halo), C3 (no route from infall; outlet list). The multi-stream held halo with an edge is
  outside its scope (open).
- closure_2026_11_22/HRE1_held_region_edge/: RESULT.md, FROZEN_CRITERIA.md, HRE1.lean (Lean style), compile.txt,
  run_commands.txt, hre1_numbers.py (head), hre1_numbers.json (z = 0 cells: x_k, x_ta, Q_k, W_k, N_s_ref, v_max^2,
  F4' reflected bound 40-96 / 44-107, F5 conversion bound 0.054-0.122). Edge tension per unit area W(P_X); in units
  G = a0 = M_b = 1 the total edge force is 4 pi R^2 W(P_X) = R^2 w(s_X).
- closure_2026_11_22/HRE2_falling_edge_dynamics/: RESULT.md, FROZEN_CRITERIA.md, hre2_shells_pc.py (held shells,
  truncated functional, edge force lambda R_e^2 w(s_X)/dq on the outermost held shell; reading (H)), run_commands.txt,
  hre2_shells_A1_eta005.json (t_se of 4 cells at eta 0.005: canonical k2 9.4 22.34, 11.5 9.83; alt k2 9.4 24.38,
  11.5 10.42 time units; drift pre-clip 1.8e-4 to 3.4e-4). Known: KA-E failed at eta 0.02, passed at 0.005.
- closure_2026_11_22/PMX1_phase_mixed_held_halo/RESULT.md (head): f_osc tolerance F1 all-cells 0.58-0.66 (canonical),
  0.57-0.64 (alt); phase mixing settles held charge on the law for small f_osc.
- closure_2026_11_21/CLA2_clumpy_assembly_clean/RESULT.md (head) and FROZEN_CRITERIA.md (grep): f_k = fraction of the
  charge inside R_k with n_peri >= k, 0.81-0.96; D_k band [0.794, 1.26].
- closure_2026_11_22/STP1_stopping_term/RESULT.md (head): sink 2e-15 to 4e-13 per Hubble time; Pi = 0.49-0.50.
- closure_2026_11_22/MDF1_mass_defect_payment/RESULT.md (head): Pi_W 0.44-0.48; momentum unpaid in reading (O).
- closure_2026_11_21/ACT2_candidate_action_term/RESULT.md (grep): switch at the element's k-th crossing, at the crossed
  shell's apocentre (radial v = 0) in reading (O).
- closure_2026_11_21/RRG1_rearrangement_budget/RESULT.md (grep: k-th caustic, C_R).
- Not read beyond the caller's summary: CPF1, NDT1, GLR1 RESULT (its shell code reached via HRE2's copy), SHK4. Disclosed.

Code plan: mse1_derive.py (sympy: control-volume momentum and energy of a stationary edge layer fed by converting
streams; required flux; dissipation; mass budget; law force-free check), mse1_numbers.py (per cell analytic numbers),
mse1_shells.py (copy of HRE2's hre2_shells_pc.py, modified: collisionless stream shells injected inbound, counted
pericentres, conversion at the edge crossing with the converting element's momentum kept in the held phase),
mse1_grade.py, MSE1.lean + MSE1_MUTATE.lean (compile from fable_independent_2026/lean_2026 with `lake env lean`).
