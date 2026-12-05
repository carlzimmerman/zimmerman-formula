# MSC1 frozen criteria: the moving Sun's inner core at P9 (the decisive calculation MVS2 names for G3 and G9)

2026-12-04. Frozen before any MSC1 script, run or number exists. Information only: this lane changes no gate word and
adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2).
Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle or cold dark matter.
Files read only: MS3 (`closure_2026_11_06/MS3_moving_sun_light/`), AC15, AC24, MVS1, MVS2, KFR1.

## 0. The question and the reading

MVS2 (`closure_2026_12_04/MVS2_moving_sources_independent_review/REVIEW.md:188-211`) names the computation that turns
the bracket for the moving Sun's core at P9 (3e-5 of Mars's line if hydrostatic, 43 / 49 times if fully lopsided,
REVIEW.md:58-62) into a number. This lane runs it. The reading is MVS2's "hybrid op" reading (REVIEW.md:112-116,
:122-130): rule 6 supplies the ambient (the law's phantom at the Sun, 0.0447 / 0.0514 Msun/pc^3,
`closure_2026_12_04/MVS1_moving_sources_at_p9/mvs1.py:136-138`), mu_K = 1e9 per Mpc acts in the khronon's operator for
the moving Sun inside R_3. Under the record's primary reading (rule 6 overriding) motion changes nothing and this lane
is not needed; under ACTION_ONLY (JDB1 Case A) G3 fails at rest. Neither is changed here.

## 1. System and equation of state (quoted from the record)

- Barotropic Euler past a point mass: `action_search_2026_11_05/AC15_moving_sun_nonlinear/README.md:17` "The evolution
  is barotropic Euler with h = gamma q (S1c), i.e. a Gamma = 2 gas past a point mass." Global Bernoulli, :14
  "gamma q = c_gal^2 + Phi_N + (V^2 - w^2)/2".
- At P9 with mu_K in the operator: `closure_2026_12_04/MVS2_moving_sources_independent_review/REVIEW.md:196-197` "the P9
  equation of state h = q / chi_inf, chi_inf = 1/gamma_L + mu_K^2 / K"; `closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md:169`
  "(h = rho / chi_inf, 2.9e8 times softer than at mu_K = 0)". gamma_L = K L*^2 / 2, K = 4 pi G, L* = 24 pc (as MVS1 /
  MVS2; L* enters chi_inf at 3.5e-9 relative at P9), mu_K = 1e9 / Mpc.
- Pressure p = q^2 / (2 chi_inf), sound speed c^2 = q / chi_inf. The charge's own gravity is dropped (the largest core
  is 4.6e-9 of the Sun's mass); the screening term is dropped as in AC15 (README.md:12-13).
- Solver: a COPY of `closure_2026_11_06/MS3_moving_sun_light/hydro_ms3.py` (the original is never edited), same HLL /
  minmod / RK2 / chunked right-hand side, with a core mode added. In legacy mode (no core option) every floating-point
  operation is the original's (checked by KA1).

## 2. Units, domain, grid

- Code units: length R_A = 2 GM_sun / w^2 with w = 229.8 km/s (the Sun's speed through the Milky Way's clock, MVS1 /
  KFR1), velocity w, GM = 1/2, charge in units of chi_inf w^2 (so h = q in code, the MS3 formulas with M = 1). The
  ambient wind charge is q_w = rho0 / (chi_inf w^2) = 1 / Mach^2 (canonical / alt rho0 0.0447 / 0.0514 Msun/pc^3).
  Mass unit M_u = chi_inf w^2 R_A^3; acceleration in the grader G M_u / R_A^2.
- Domain r in [R_sun, 4 R_A], R_sun = 6.957e8 m; theta in [0, pi], axisymmetric about the wind axis (upstream pole
  theta = 0, as MS3).
- Grid ladder (log r, uniform theta), as MS3: coarse (d ln r 0.05, 80 theta cells), medium (0.025, 160), fine (0.0125,
  320). Graded ladder: (coarse, medium, fine). An ultra rung (0.00625, 640) may be run for the supply-mass cells if the
  budget allows; it is reported beside and then replaces coarse in the ladder (medium, fine, ultra).
- Density floor 1e-24 code (the wind is about 4.6e-14 code); legacy mode keeps the original 1e-14.
- Run length t_end = 10 R_A / w (about 2.5 days), snapshots at t = 6, 7, 8, 9, 10. The graded value is the
  five-snapshot mean X; the time spread S = max - min over the five.

## 3. Initial state and frozen core masses

- Frozen core masses: 1e20, 1e21, 1e22 kg and the supply values 7.958e21 kg (canonical) / 9.150e21 kg (alt)
  (MVS2 REVIEW.md:40). Each runs on its footing's wind: canonical {1e20, 1e21, 1e22, 7.958e21}, alt {1e20, 1e21, 1e22,
  9.150e21}.
- Initial core: the hydrostatic Sun-centred atmosphere at P9, q = chi_inf GM (1/r - 1/r_c) for R_sun <= r < r_c
  (MVS2 REVIEW.md:210-211, `mvs2_check.py:301`), at rest, r_c set by root-finding so the discrete charge sum over the
  core equals the frozen mass to 1e-12 relative on each grid. Outside r_c: the ballistic (pressureless) primary stream
  of the wind (AC15 grade.py:187-206 density; velocity from energy and angular momentum), floored.
- The inflow over a run (Hoyle-Lyttleton rate pi R_A^2 rho0 w, about 6e4 kg/s) adds about 1e10 kg in 2.5 days: the
  masses stay frozen to better than 1e-9. The charge sum at each snapshot is reported.

## 4. Boundary conditions

- Inner (r = R_sun): reflecting (no charge flux into the Sun). Stated as an assumption.
- Outer (r = 4 R_A), the two readings at equal strength:
  - **Reading S (the khronon shocks; Hoyle-Lyttleton inflow).** Ghost cells hold the wind's ballistic primary stream
    where it is incoming at 4 R_A (density q_w n_b, n_b the point-mass focusing factor of the primary stream; velocity
    u_r = -sqrt(1 + 1/r - b^2/r^2), v_theta = b/r, the theta component scaled to the cell average as MS3 does for the
    axis); where the ballistic stream is outgoing, zero-gradient outflow with u_r = max(u_r, 0) (MS3's downstream
    rule). Streams converging on the downstream axis shock in the solver (the Euler shock proxy, as AC15 / MS3).
  - **Reading N (the khronon does not shock; zero inflow).** The outer face carries no charge flux and no tangential
    momentum flux; its normal momentum flux is the wind's stagnation pressure P_ext(theta) = q_w n_b u_r^2 where the
    ballistic stream is incoming at 4 R_A, zero elsewhere (Newtonian impact). Ghosts are reflecting copies (for
    reconstruction slopes only).
- Static control (KA2): no wind (q_w = 0, P_ext = 0), outside r_c at the floor and at rest, outer wall.

## 5. Quantities (per snapshot, per run)

From the charge field m_i = q_i dV_i (all charge in the domain; the ambient beyond 4 R_A is MVS2's analytic part):
moments I_l = sum m_i r_i^l P_l(cos theta_i), l = 0..24, interior/exterior split at the evaluation radius (AC15
grade.py:86-102 formula); the Sun's acceleration a_sun = G sum m_i P_1 / r_i^2 along the axis, subtracted (relative
acceleration planet minus Sun, AC15's convention, which carries the drag on the Sun). Field evaluated on 721 theta
points in [0, pi] (max over all theta; the planets' real geometry, theta in [23.4, 156.6] deg from MVS2 REVIEW.md:60,
reported beside).

- **Mars** (1.524 AU, line 1.4e-15 m/s^2) and **Saturn** (9.58 AU, line 7.0e-15 m/s^2): max_theta |a_rel| / line with
  the monopole (a) **absorbed** (the l = 0 term removed; a constant mass inside Mercury's orbit is part of the fitted
  GM_sun, MVS2 M2) and (b) **counted** (AC15's grader convention).
- **alpha2-equivalent at 1 AU** (MVS1 mvs1.py:348-353, C8's convention, MVS2 N4): max_theta |a_(l=2)(1 AU)| /
  (GM_sun / AU^2 (w / c)^2), ratio to the line 2.4e-7. The same in both conventions (l = 2 only).
- Reported, not graded: the l >= 2 part at Mars; a_sun (the drag) over Mars's line; G2-style max - min at Mars;
  Saturn's Q_eff over Park's 5.2e-27 s^-2; charge sum; the core's shape (radius of q = 1e-3 q_max per theta, l = 1..4
  fractional moments).
- For each footing / reading / mass / convention the **graded ratio** is R = max(Mars, Saturn, alpha2).

## 6. Convergence and words

Per graded quantity over the ladder (X_1, X_2, X_3 coarsest first), D = |X_3 - X_2|, S = largest time spread on the
three rungs. Bracket L = max(0, min X - D - S), U = max X + D + S.

- CONVERGED if D <= 0.3 max(X_2, X_3) (the change between the two finest grids is under 30 %), or U < 1e-2 (the
  quantity stays two decades under its line on every rung, so no word can move).
- Words per footing, reading, mass and convention:
  - `NOT DECIDED (KNOWN ANSWER FAILED)` if any of KA1-KA3 or the power control fails.
  - `NOT DECIDED (COMPUTE)` if any run of the ladder is missing, with the numbers reached and the exact run that would
    decide.
  - `NOT DECIDED (CONVERGENCE)` if any of the three quantities is not CONVERGED.
  - `UNDER THE LINE` if U < 1 for Mars, Saturn and alpha2 (largest ratio reported).
  - `OVER THE LINE` if L > 1 for at least one of the three (the ratio and the convention reported).
  - otherwise `NOT DECIDED (CONVERGENCE)`.

## 7. Known answers (each must pass; outputs committed before any P9 run)

- **KA1 (MS3 / AC24 reproduced, mu_K = 0).** The copy in legacy mode reruns M234 TRANSMIT UNIFORM coarse t_end 1000.
  (a) Its snap_04 equals the committed `action_search_2026_11_05/AC24_moving_sun_powered/parts/M234_transmit_uniform_coarse_t1000/snap_04.npz`
  bit for bit in q, u, v. (b) MS3's grader path (`ms3_grade.py` field_fixed / grade_snap, executed from the original
  files) applied to the new snapshot reproduces MS3's tabulated `rows_cache.json` entries for that snapshot (q and q_B
  readouts, 12 cells, 7 gates) to 1e-12 relative. (c) This lane's own field code, given the same charge and AC15's
  core cap, reproduces those G1 / G2 / G3 values to 1e-9 relative.
- **KA2 (static spherical core at P9).** The static control at 7.958e21 kg on coarse, medium and fine: (a) l = 1..24
  fractional field at Mars, max_l |a_l| / |a_0|, at most 1e-10 (solver precision); (b) charge sum conserved to 1e-10;
  (c) median |q / q_hs - 1| over r in [2 R_sun, 0.8 r_c] at most 2e-2 on medium and fine, q_hs = chi_inf GM (1/r -
  1/r_c).
- **KA3 (linear wake, MVS2's closed form).** A weak source's linear wake lambda(T) = alpha T on [2 R_A, u x 230 Myr]
  along the downstream axis, deposited in the axis cells of a log-polar grid (d ln r 0.0125, 640 theta cells), put
  through this lane's field code, gives Q_eff at Saturn within 2 % of MVS2's closed form (5/4) sqrt(7/3) G alpha / s
  (REVIEW.md:37, `mvs2_check.py:215`) on both footings. (The inner domain holds no wake, so the solver is not run in
  this limit; KA3 tests the field code on an extended, lopsided, off-centre source of the kind the upper bracket
  assumes.)
- **Power control P1 (gating).** Reading S, canonical, 7.958e21 kg, coarse, with the wind charge multiplied by 1e12
  (ram pressure comparable to the core's): the absorbed Mars ratio must rise at least 1e4-fold over the base coarse
  run. If it does not, the grader has no shown power and every word is NOT DECIDED (KNOWN ANSWER FAILED).

## 8. Twins (planted errors; each must bite)

- **T1 (stiffness off by 1e3 in the solver's equation of state)**, the KA2 configuration on coarse: KA2 must fail.
- **T2 (the grader removes l = 1 instead of l = 0 as "absorbed")**, regraded on the supply-mass cells: the absorbed
  word must change.

## 9. Compute (strict)

One process at a time, `caffeinate -i nice -n 17 python3 -I -B`, OMP_NUM_THREADS=1, chunked right-hand side,
checkpoint every 120 s and on SIGTERM (exit 3; rerun resumes), status line to `work/status.txt`, RSS guard 1200 MB.
`memory_pressure | tail -1` read before each batch; go at 20 % free or more. Order: KA1, KA2, KA3; then coarse for every
case, medium, fine. Budget about 12 CPU-hours, 16 at most; if the ladder cannot be finished, NOT DECIDED (COMPUTE) for
the missing cells with the run that would decide. Checkpoints and snapshots stay in `work/` (git-ignored). No network.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
