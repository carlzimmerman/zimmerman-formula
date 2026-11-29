# OUT1 INVENTORY (written before FROZEN_CRITERIA.md and before any script or number of this lane)

Lane OUT1, "an outlet in the action": does the action AS WRITTEN (PAPER70 Eq. A with the adopted blend) contain an
energy-and-momentum outlet at a moving conversion front that the closed outlet lanes did not write? Door: NOGO1 H8.
Scratch lane, untracked; nothing committed, pushed, stashed or downloaded; no existing file edited. Cold dark energy is a
gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.
kappa = 1/2 FITTED; not theory closed. Not blind: I read the cited RESULT files (and the numbers in them) before freezing.

Paths: c06 = closure_2026_11_06, c20 = closure_2026_11_20, c22 = closure_2026_11_22, c24 = closure_2026_11_24,
P70 = qwen_claude_field_theory/papers_2026/PAPER70_field_equations_closure_2026.tex. Folders not opened (sealed):
dr4_push_2026_11_05, closure_2026_11_25, the other folders of closure_2026_11_28.

## A. The action and its equations (what is "as written")
- P70:54 the operative Lagrangian (Eq. A): [R - 2 Lambda + 2 mu_K^2 (Q-1)^2]/(4K) + P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P.
- P70:62 adopted blend F = b^2 f(Pi/b), b = rho_DE; f = q^2/2 for q >= 1; field equations hold with Pi_+ read as F'(Pi);
  stress term Pi F'(Pi) h_mn (QX17D); "non-radial (l >= 1) modes are untested".
- c06/BL3_blend_3d/bl3.py:32-37: fprime(q) = 0 for q <= 0 (the stiffness is identically off where Pi <= 0).
- P70:69 (E2) P equation and lambda = (1 + gamma_L Pi_+) n.d ln N + gamma_L n.d Pi_+ (N = 1/Q, the lapse).
  NOTE: this lambda has a gamma-INDEPENDENT first term; the brief's sentence (lambda proportional to gamma_L) is checked
  here, not assumed.
- P70:70 (E3) conserved current n^m rho_Q - lambda P^m / Q; P70:75-76 the stress tensors T^Q, T^W (:75) and T^P (:76).
- P70:90 and c06/QX17B_adm_lean_solutions/RESULT.md:21-23: "the P sector's momentum density vanishes on shell" (Lean
  momentum_density_zero), so the momentum constraint is GR's. P and N carry no time derivatives: the P equation and
  the lapse equation are leaf constraints (P70:89).
- c06/QX17B_adm_lean_solutions/RESULT.md:32 P equation with c restored, (1 + gamma_L Pi_+/c^2) A_i + ..., gamma_L =
  K Lstar^2/2, K = 4 pi G; RESULT.md:41 tensor modes at c_T = c.
- c06/QX17B_adm_lean_solutions/FROZEN_CRITERIA.md:5 Lstar = 21.7 / 22.9 pc (canonical / alt); mu_K = 0 in galaxies and
  the Solar System (record).
- c06/SV2_causality/README.md:57-58 (iter_2): leaf-mode dispersion omega^2 = (Pi + l2 k^2)/(1/Z + alpha/(2K)),
  Z = K f(k_hat) + gamma k^2 (alpha = beta = lambda_kh = 0 in v3s); :28 the instantaneous mode's energy is second
  order, c^2 dq ~ 1e-86 J/m^3; :37 t_dyn = (4 pi G Pi)^-1/2.

## B. The deficit the outlet must close (numbers to be graded against)
- c24/MSE1_multistream_held_edge/RESULT.md:16 ENERGY NEEDS AN OUTLET: D >= T^2/(2 Phi) (FROZEN_CRITERIA.md:37; one
  stream D = T (v - V)/2); :43 sticking supply 0.13-0.24 / 0.12-0.23 of the tension's momentum; :56 sticking at V = 0
  must remove P_out = F_T v_k/2 = 0.53-0.56 M_b v_f^2 per t_unit (1.9e34 to 1.0e37 W).
- c24/MSE1_multistream_held_edge/mse1_numbers.json: per cell (z 0, k 2/3, log M_b 9.4/10.45/11.5) x_k, x_ta, F_T,
  v_k, Qdot_law, Lambda, P_out_W, Rdot_k_kms. mse1_numbers.py (read): F_T = x_k^2 w(s_X), w(s) = -s - ln(1-s),
  Plummer b = 0.3, v_k^2 = 2 Int_{x_k}^{x_ta} g_law, Qdot = Q' (8/9) x_k / t0, Lambda = F_T/(v_k Qdot), P_out = F_T v_k/2.
- c24/MSE1 RESULT.md:103: not covered: non-radial orbits, non-spherical edges.
- c22/MDF1_mass_defect_payment/RESULT.md:17, :88-89: front four-vector spacelike, V = (8/9) R_k/t, V/c 7.0e-6 to
  4.9e-5; Pi_W = 0.439-0.481 / 0.444-0.483 of a column weight; mdf1_numbers.json per cell (V_over_c, Pi_W).
- c22/HRE1_held_region_edge/RESULT.md:33-36: static slaving wherever gamma_L = 0 or div P < 0; "An edge needs a shell
  where div P < 0 ... There gamma_L is off"; :49 gravity on the skin -2.03 to -2.11 of the tension; :64 ACT2's skin
  0.11 pc (hre1_numbers.json delta_pc).

## C. Outlets already closed (do not redo; what each covered)
- c22/STP1_stopping_term/RESULT.md: an ADDED dark-energy scalar psi; count-step payment NOT CONSTRUCTIBLE (step
  theorem: psi's share of the jump is exactly 0); sink via a0 -> a0 exp(beta psi) is 2e-15 to 4e-13 of the oscillation
  energy per Hubble time at c_psi = c.
- c22/RAD1_slow_sink_window/RESULT.md:17, :106-112: an ADDED slow scalar psi (c_psi < c, preferred-frame kinetic term),
  sourced by the held sector through W (i) or the clock's pressure (ii); NO WINDOW (0.5-3.1 % in 2 Gyr where waves
  escape). It did NOT treat the clock's own modes (tensor, leaf, dust acoustic) or the gamma_L sector.
- c22/MDF1: rest-mass decrement pays energy, not momentum (timelike vs spacelike four-vector).
- c22/SHK1-SHK4: shock heat / cooling / heat-free held phase / interpenetrating phases: off the layout or NOT EVALUABLE.
- c22/DSW1: NO-GO for a switch carried by an order parameter alone; C4 rate-independent dissipation NOT CONSERVATIVE.
- closure_2026_11_10/VSH1_viscous_shock_settling: an added viscosity settles behind a shock but holds 1.4 M_b, 1-3.5 %
  of the law's halo (supply short).
- c24/NOGO1_counted_once_halo_no_go/THEOREM.md:37 (H8 row), :136-140 ("OPEN only for an outlet not yet written"),
  :159 ("Relativistic completion: not computed (gamma_L terms <= 1e-10, QX17)").

## D. Requirement rows an outlet may not break
- c20/SLR1_second_law_requirements/REQUIREMENTS.md:30 H6 (c_s today <~ 270-330 km/s), :31 H7 (c_s <= 6-13 km/s at
  z 2-3, forest scales), :32 H8 (extra mass on the exact field <= 0.33 / 0.19 of baryons; no net contraction), :34 H10
  (Solar System), :35 H11 (collisionless Bullet), :36 H12 (health: no ghost, no gradient instability, second order).

## E. The mechanism candidate (context)
- c22/MECHANISM_CANDIDATE_2026_11_23.md and FORMAL_MECHANISM_2026_11_23.md: A1 one state per point, A2 conversion paid
  by the infall, A3 pay or reflect; Newtonian, spherical; "An action: ... a boundary condition ... assumed, not derived".

## F. What is already on the record about this door, and what is not
- Already: gamma_L is off in the edge shell (HRE1:35, from div P < 0); the P sector carries no momentum density
  (QX17B Lean, static/ADM statement); tensor speed c (QX17B); leaf dispersion around a Pi > 0 background (SV2).
- Not on the record (this lane): lambda at a MOVING front and its second flux; the P/F sector's clock-frame energy
  flux at a moving front (not only the momentum constraint); the gamma_L terms' size at R_k cell by cell against the
  MSE1 deficit; non-spherical (quadrupole, spin) momentum exchange against the deficit; emission into the clock's own
  modes (tensor, leaf, dust acoustic) as an outlet, cell by cell.
