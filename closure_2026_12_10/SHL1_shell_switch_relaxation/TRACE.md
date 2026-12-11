# SHL1 TRACE: what the record evolved, where 59.5 M_b comes from, what CTS1 graded

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Written before any graded number of this lane. Paths relative to the repo root.

## 1. TFD1 (closure_2026_11_29/TFD1_third_caustic_dynamics/)

- README.md:28 names "a unique algebraic standing mass in the fully polarized, zero-stiffness limit". BARYON_BUDGET.md:3-6
  gives it: U(P) = G(B+C)/r^2 with 4 pi r^2 P = C, U(P) = KP/(1-K|P|/a0), so C^2 + B C = B A, A = a0 r^2/G,
  C_0(B, r) = [sqrt(B^2 + 4 B A) - B]/2. BARYON_BUDGET.md:8 shows the shell force is restoring about it.
- Evolved equations: evolution/RESULT.md:66-71 (code evolution/check.py:99-103), branch mu_K = gamma_L = 0, already
  polarized shells of conserved charge q = C/M_b, x = r/r_M: d^2x/dtau^2 = q/(x^2 - q) - (m + q)/x^2, x^2 > q;
  equilibrium m (x_e^2 - q) = q^2 (RESULT.md:75). Only a prescribed contraction of baryons was evolved (README.md:11);
  stiff/RESULT.md:7-11 solves static boundary problems with gradient stiffness Gamma = 2 pi G L*^2, mu_K = 0.
- Same quantity as this lane's stiff rest radius: with m = 1, q in M_b, x^2 = q + q^2 = (G q/a0)(1 + q/M_b) in r_M^2,
  i.e. r^2 = (G q/a0)(1 + q/M_b); and C_0 with B = M_b, C = q is the same quadratic. TFD1's shell force equals this
  lane's T4 acc(r) = a0 c^2/(r^2(r^2 - c)) - G M_b/r^2 (c = G q/a0), written as a0 u/(1-u) - G(M_b+q)/r^2.
- Convention differences: (i) TFD1's "zero-stiffness" means gradient stiffness gamma_L (L*) = 0 together with
  mu_K = 0; this lane's "stiff limit" means M_c = 0, i.e. m = mu^2 -> 0 (no cold mass), with no gradient term at all.
  (ii) TFD1 uses physical kpc / Msun / km/s and dimensionless x = r/r_M, tau = t sqrt(a0/r_M); this lane uses SI.
  (iii) TFD1 does not print C_0 for a point mass of 6e10 Msun, so KA3 compares with the TFD1 formula, not a printed row.

## 2. 59.5 M_b and the layout MK1 assumed

- closure_2026_11_09/PD1_phantom_is_dust/RESULT.md:125-126: the dust in the Lagrangian sphere of the turnaround shell
  is a fixed 59.5 M_b for every mass (seed M_b (1 + R)); :43 the same share graded on KiDS (-0.64 dex).
- fable52_push/MK1_one_dust_constant/RESULT.md:54 (row 5 SPARC, <= 7.08 / 5.62) and :55 (row 6 KiDS host-free,
  capped, <= 1.00 / 0.765). :66-71: with the cap, total charge (halo plus dust) ends at PD1's 59.5 M_b and the dust
  only moves the share inward (x_c = 57.5 / 31.5 / 9.8 r_M at m r_M = 1e-3 / 1e-2 / 0.1). :76-78: row 5's capped
  halo runs out to about 60 r_M. :85-86: "Only static states are graded"; whether a falling clock reaches the
  static capped state was left open. :97: "Spherical symmetry and statics throughout".
- So both rows assumed the STATIC capped layout at today's (single, constant) stiffness mu_K, not an evolved one.
  This lane's g_f (static state at mu_f with q_tot = 59.5 M_b) is that layout's reduction (Hernquist baryons, r_min
  core) in the lane's model, not MK1's grader.

## 3. CTS1 rows for the three histories (closure_2026_12_10/CTS1_clock_time_stiffness_regrade/)

History definitions in CTS1: cts1_grade.py:79-83 (`mu_step`: dust for z >= z_s, 2 pi/lambda_L below;
`mu_const_below`: dust for z >= z_s, mu_L below), :91-98 (`mu_floor`: 17.02 for z >= 2, ln mu linear in ln a between
z 2 and z 0.5, mu_h below; optional dust above z 3). Numbers below are arm S (split growth law), n = 4, read from
cts1_a1.json (keys given); nothing recomputed.

- H1 floor, mu_f 1.00 / 0.765: CTS1's floor rows equal H1 on z <= 2 exactly; above z 2 they are 17.02 to z 3 then dust
  ("dust>z3") or 17.02 back to z 3400 ("literal"); H1 is not defined above z 2 (the galaxy starts at t_2). Nearest:
  `forest_floor["W_canonical_hi|dust>z3"]` S: dchi2 0.0027, amp +0.018 %, T^2(1 h/Mpc) 0.921, G-H5c/G-H5a/G-H6 PASS;
  `forest_floor["W_alt_hi|dust>z3"]` S: dchi2 0.0031, amp +0.025 %, T^2 0.899, all PASS. NUM_RESULT_A1.md:54-55: the
  literal floor fails all three gates (arm S dchi2 438). Exact for the lane's interval only, not for the full history.
- H2 late step (17.02 until z 0.5, then mu_f): not graded by CTS1. Its step rows (`step["6.2832|0.5"]`, mu 1.00:
  arm S dchi2 1.7e-4) and E-host rows (`E_host["W_canonical_hi"]`, `["W_alt_hi"]`; NUM_RESULT_A1.md:46,48) have DUST
  before z 0.5, not 17.02.
- H3 early step (mu_f from t_2): not graded by CTS1 exactly. Nearest rows `step["6.2832|2.0"]` (mu 1.00) and
  `step["8.2133|2.0"]` (mu 0.765) have mu_f below z 2 (as H3) and DUST above z 2: arm S dchi2 0.030 / 0.037, amp shift
  +0.22 % / +0.34 %, G-H5c and G-H5a PASS (NUM_RESULT_A1.md:32-33); no T^2 is printed for step rows.

## 4. DJN1 A1 equations reduced here (closure_2026_12_10/DJN1_dynamic_join/RESULT_A1.md)

- :19 L = -rho S - K rho^2/(2 m(theta)) + P d_x S - W(P) - Phi_x^2/(2K) - rho_b Phi, K = 4 pi G, v = theta_x,
  N = rho + P_x.
- :27-30 EL: lock rho = -(m/K) S; EL_P: S_x = W'(P); EL_Phi: Phi_xx = K (rho_b + N); charge
  N_t + (N v)_x = -m'(theta) S^2/(2K) (dropped here, as the criteria state).
- :40-42 eom: d_x(v_t + v v_x) = -K(rho_b + rho) + (W''(P) - K) P_x; the Bernoulli form used per shell is
  v_t + v v_x = S_x - Phi_x.
- :35-38 energy law: H_t + F_x = Phi d_t rho_b on shell (no outlet); with an explicit m(t) the Lagrangian's time
  dependence adds dH/dt = -(m_t/(2K)) integral S^2 dV (criteria section 3), static baryons so the rho_b term is zero.
- Spherical reduction used here: (1/r^2) d_r[r^2 P(S_r)] - (m/K) S = N, Phi_r = G(M_b + q)/r^2, dv/dt = S_r - Phi_r.
