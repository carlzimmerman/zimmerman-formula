# RMF1 inventory: what the record computed about the clock's fold, shocks, junctions and the moving front

Lane RMF1 (junction conditions of the action and the moving front). Written before the criteria and before any
derivation. Read-only sources; each entry gives path:line, what that lane computed, and what it left open.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is a
gravitating field component, never a particle.

## A. The theory as specified

- `closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md:53-61` (the action),
  `:75-86` (Q, n, h, A, D, Pi), `:92-105` (E1-E5 and the stress tensors). Computed: nothing new; it is the specification.
  Open: `:260-262` (limit 6 / L5) "Past shock formation, the action alone does not fix the solution"; rules 5 and 6 are
  stated on top of the action (`:135-141`), so G0 FAILS (`:164-188`).
- `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md:1-9`: the covariant Euler-Lagrange set, CERTIFIED against
  a direct sympy variation (residuals at round-off). Open: weak (distributional) solutions; no junction conditions.
  `closure_2026_11_07/QX17D_blend_field_equations/`: the blend's stress term, certified (RTS1 `:115-116`).

## B. The fold and post-fold continuations

- `rebuild_2026_10_22/X14_caustic_completion/README.md:11-21`: caustics of the khronon dust are generic (irrotational,
  mimetic in the zero-charge limit). `:26` and `:49`: C9 adhesion has no scale but is non-variational (sticky merger
  Delta E = -m1 m2 (v1 - v2)^2 / (2 (m1 + m2))). Open: whether any extremal of the action passes the fold.
- `closure_2026_12_05/X14B_fold_completions_clebsch_solid_vector/RESULT.md:1`, `:31-39`: every pasted fold completion
  (Clebsch clock, solid, Maxwell vector, Mexican hat, C1 at P9) FAILS in the form graded. Open: the action's own corner
  conditions were not derived.
- `closure_2026_11_21/CPF1_clock_past_the_fold/RESULT.md:14-20`: envelope clocks: the max-tau sheet = X14 C9
  (adhesion, `:57`: phi_t + |grad phi|^2/2 + Phi = 0 in the vanishing-viscosity limit, i.e. a continuous phase), the
  min-tau sheet FAILS AT H12 because the clock jumps. `:29-36`: the charge obstruction (N(< R_fold) <= Q_ta; D <= 0.08-0.23
  against 0.794). `:37-40` (A2): a negative layer of the sign-indefinite charge div P can cancel the excess. Open: the
  covariant junction behind "the clock jumps"; a moving front.
- `closure_2026_11_21/CSK1_caustic_count_key/RESULT.md:11-14`: the caustic-count key k = 2, 3 FAILS AT H9 on the sheet;
  `:30-32` f_k numbers. Open: a mechanism for the count.
- `closure_2026_11_22/STP1_stopping_term/RESULT.md:14-29`: NOT CONSTRUCTIBLE (payment); "At a count step, every field's
  canonical data are continuous", so the jump costs a fixed state-function difference. This is the spacelike-junction
  statement for an instantaneous switch. Open: a timelike (moving) front.
- `closure_2026_11_28/CKC1_count_key_carrier/RESULT.md:13`, `:22-28`, `:34-38`, `:53-62`: U1: switching the stiffness at
  fixed charge costs (K n / 2)(mu_in^-2 - mu_out^-2) per unit charge, 5.653-128.6 (canonical) / 10.62-241.5 (alt) times
  the generous infall budget KE_max = 60.5 G M_b / R_k, payable in 0 of 16 cells; A1 (`:65-73`) the strong-shock identity
  e2 = u^2/2 into cold upstream; A4 (`:75-90`) shock-or-cross. Per-cell numbers `ckc1.out` (U1 block) and the code
  `ckc1.py:186-227` (c_in = h_in / 2, h_in = 4 pi G rho_law / mu_in^2, mu_in = 1.00 / 0.765 per Mpc, R_k from CPF1's
  `cpf1_screen.json` b2). Open: Newtonian only; no front (the cost is charged at a point, not across a moving surface);
  "relativistic" not treated.
- `closure_2026_11_28/OUT1_outlet_in_the_action/RESULT.md:14-21`, `:39-47` (L2: the P, W, Q sectors carry zero energy flux
  in the clock frame at any front speed; with the blend F' = 0 for Pi <= 0 the skin is inert), `:49-54` (L3 dust branch
  c_s^2 = (Q - 1)/Q; L4 leaf mode). Open: Newtonian order, spherical, no junction derivation.
- `closure_2026_11_24/MSE1_multistream_held_edge/RESULT.md:14-16`: streams supply 0.13-0.25 of the edge tension's
  momentum; "ENERGY NEEDS AN OUTLET" (D >= T^2 / (2 Phi)). Open: relativistic completion (JCL1 E22).
- `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/RESULT.md:21-26` and
  `closure_2026_11_14/XJ1R_blind_caustic_junction/RESULT_BLIND.md:16-17`: the law unscaled inside the 2nd / 3rd caustic
  holds at flux level (FRAGILE); the "junction" there is a layout junction (where the law is applied), not a field
  junction condition. Open: which field equations make it.
- `closure_2026_12_02/CODEX_rule6_dynamics/curvature_clock/MATCHING.md:24-35`: a moving sharp boundary between an
  expanding unpolarized exterior and a stationary halo cannot share a differentiable tangential trace of Q; `:37-41`
  matching needs (V_w - V_k).A_halo = 3 H c_s^2. Open: it assumes continuity of the tangential trace of Q; the
  variational junction set was not derived.

## C. Shocks of the stiffness and the blend

- `closure_2026_11_06/FS1_fold_shock_capturing/README.md:1-20` and `closure_2026_11_06/FS2_fold_viscosity_free/README.md:1-20`:
  planar shock capturing of AC2q vs v3s; viscosity-limited (closure-A-type) weak solutions; FS2 DIFFERS. Open: the jump
  rule is the scheme's (viscous limit), not derived from the action.
- `closure_2026_11_06/EN1_shock_entropy_field/RESULT.md:1-8` and `closure_2026_11_06/SE1_shock_entropy_sector/RESULT.md:1-20`,
  `:56`: an entropy sector fails the f table; SE1 states "Shocks are not in the action. They are the conservative weak
  solutions, with Sigma >= 0 as the admissibility condition." Open: what the action itself says at a discontinuity.
- `closure_2026_11_06/BL3_blend_3d/README.md:1`, `bl3.py:20-37`: the Pi^6 blend's f'' pieces come from
  `action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json` (f'' = (734183424/8922115) q^4 on [0, 1/2],
  three polynomial pieces on [1/2, 1], f'' = 1 for q >= 1).
- `closure_2026_12_05/BL2D3_blend_shock_independent_review/REVIEW.md:9-16`, `:75`: every row breaks before T_half; the form rows
  break inside the band Pi/b in [0.540, 0.908] where the blend is not genuinely nonlinear
  (`SHK1 FROZEN_CRITERIA.md:14-18`). Open: post-breaking jump rule.
- `closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/FROZEN_CRITERIA.md:23-35`: the harness d_t Pi + div(Pi v)
  = 0, d_t v + v.grad v = -grad h, h = F'(Pi), p = Pi h - F; closure A conserves (Pi, Pi v), closure B conserves (Pi, w)
  with d_t w + grad B = 0, B = |v|^2/2 + h. `RESULT.md:163-225`: the closures differ by 19-32 % in late shock strength;
  A removes energy and makes the phase jump; B keeps the phase and makes momentum; "The record has chosen neither."
  Open: which pair, if either, the action selects.

## D. Degrees of freedom and strong field

- `closure_2026_12_05/DOF1_constraint_analysis_degrees_of_freedom/RESULT.md:13-17`, `:91`, `:122-128`: two tensor modes
  plus one scalar; on Minkowski the khronon scalar has omega = 0 at every k (a Jordan pair; zero speed); P and the lapse
  are constraints. Open: no characteristic analysis on non-trivial backgrounds beyond the linear one.
- `closure_2026_12_05/G9H1_strong_field_sensitivity/RESULT.md:1`, `:28-45`: a free-falling clock (P = 0, Q = 1) is
  exactly GR; that clock folds inside every neutron star. Open: what the clock does at that fold.

## E. The item named NOT COMPUTED

- `closure_2026_11_28/JCL1_joint_closure_statement/JOINT_CLOSURE_STATEMENT.md:40` (H12 row: "the relativistic completion is
  not solved [E22]") and `:100` ("Not computed. A relativistic moving-front solution [E22]"); scope `:107` Newtonian
  order, spherical, point-mass baryons, the record's cells. `:14`, `:71-79`: the joint is CLOSED in the member sense; the
  switch has a fixed price (5.7 to 242 times the infall), and the action has nowhere to send energy.
- `qwen4_push/QW4IDEA_113_IDEAS.md` item B8 (read-only; named in the brief): the same uncomputed item.

## F. What nobody on the record derived (the gap this lane fills)

1. The Weierstrass-Erdmann / Israel junction set of the covariant action for a corner of tau (tau continuous, its
   gradient jumping), for timelike, null and spacelike surfaces.
2. Whether that set is SHK1's closure A, closure B, both or neither.
3. A steady moving front between the falling clock and the standing state under that set, Newtonian and relativistic, in
   CKC1's 16 cells.
