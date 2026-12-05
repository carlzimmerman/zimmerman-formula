# SHK1 (blend post-breaking shock capturing) frozen criteria

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Cold dark energy is
a gravitating field component, never a particle. **This lane changes no gate word and adopts nothing**: G8b and its
limit L5 stay as the owner recorded them (`closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md`, D3).
**Footing-independent**: the harness has no a0, so every word is the same on both footings and nothing is pooled.

Committed alone, before any script, run or number of this lane. Lane id: an earlier, unrelated "SHK1" exists
(2026-11-22, `PMX1_phase_mixed_held_halo/pmx1_shk1_fluid.py`); this lane is always named by its folder
`closure_2026_12_05/SHK1_blend_post_breaking_shock_capturing/` (F below).

## 0. The question

BL2D3 (`closure_2026_12_05/BL2D3_blend_shock_independent_review/REVIEW.md`) found that BL3's spherical data break
(same-family characteristics cross) before the J <= 1/2 event in every row (form b0.8 t_b 0.01559, form b0.4
0.00951, m6 0.225545), that the form rows break inside the band Pi/b in [0.540, 0.908] where the blend is not
genuinely nonlinear, and that past breaking the action fixes the solution only after a choice of jump conditions and
of an admissibility rule. Its item 4 names the calculation done here: a conservative finite-volume solution of the
post-breaking problem, 1-D spherical then 2-D axisymmetric, under two closures side by side.

## 1. The system and the two closures

d_t Pi + div(Pi v) = 0, d_t v + v.grad v = -grad h, h = F'(Pi), F(Pi) = b^2 f(Pi/b) for the blend (f'' from
`action_search_2026_11_05/AC21_smooth_3d/iter_6_fast_decay/form.json`, f'' = 1 for q >= 1; f'(0) = f(0) = 0),
F = Pi^6 / 6 for m6 (h = Pi^5). Pressure p = Pi h - F, sound speed c^2 = Pi h' >= 0. Soft cells: BL3's soft labels
(Pi_0 <= 0) carry no charge and no force in BL3's harness (`bl3.py:73-78`); in the Eulerian weak solution they are
the vacuum region Pi = 0. Their labels are kinematic markers only and are not graded.

- **Closure A (charge + momentum):** conserved (Pi, Pi v); flux (Pi v, Pi v v + p). The viscous-limit closure.
  Energy (Pi v^2/2 + F, flux (E + p) v) is then not conserved at shocks.
- **Closure B (charge + Bernoulli):** conserved (Pi, w) with w the covariant velocity (w_r = v_r, w_theta = r v_theta),
  d_t w_i + d_i B = 0, B = |v|^2/2 + h (the potential-flow law of a single-valued phase). Momentum and energy are then
  not conserved at shocks.
- The record has chosen neither. Every graded number is given for both; the difference is itself a result.

## 2. Scheme (one code path for 1-D spherical, 1-D planar and 2-D axisymmetric)

- Finite volume, cell averages; MUSCL reconstruction of primitives (Pi, v) with the minmod limiter; HLL flux; SSP-RK2
  (Heun); CFL 0.4 on the largest signal speed (|v| + c over the grid, both directions in 2-D).
- HLL wave-speed bounds: S_L = min(v_L, v_R) - cmax, S_R = max(v_L, v_R) + cmax, with cmax the largest c(Pi) over 9
  equally spaced Pi in [min(Pi_L, Pi_R), max(Pi_L, Pi_R)] (the blend's c is not monotone in Pi, so endpoint speeds
  are not bounds).
- Geometry: 1-D spherical cell volumes (r_+^3 - r_-^3)/3, face areas r^2; closure A's pressure enters as the face
  flux plus the well-balanced source p_i (A_+ - A_-); closure B's w_r equation has no area factor (a gradient). 2-D
  axisymmetric (r, theta in [0, pi]) on volumes (r_+^3 - r_-^3)/3 (cos theta_- - cos theta_+), dimension by
  dimension; A uses the spherical-coordinate momentum equations with the well-balanced pressure sources and the
  centred v_theta^2 / r, v_r v_theta / r, cot terms; B uses d_t w_r + d_r B = 0, d_t w_theta + d_theta B = 0. Axis
  faces have zero area; ghost cells mirror with v_theta -> -v_theta.
- **Admissibility rule (frozen, a choice):** the numerical viscosity of HLL-MUSCL, i.e. the vanishing-viscosity
  selection with viscosity on the conserved pair of each closure. For closure A it is checked against Liu's
  E-condition (KA2).
- **Soft side / vacuum (MSC1 D2 guard):** Pi floor 0; closure A's velocity in cells with Pi < 1e-9 is desingularised
  (v = sqrt(2) Pi q / sqrt(Pi^4 + max(Pi^4, 1e-36))) and q reset to Pi v; closure B evolves w everywhere (the phase
  is defined in vacuum: pressureless there). Diagnostics written every output time: max |v| over cells with
  Pi > 1e-6 max(Pi) ("charged speed"), the charge in cells below that, min Pi, and the number of vacuum/charged
  transitions per ray in r in [0.6, 1.6].
- **Spurious l = 1 guard (MSC1 D3):** in every l = 2 run (equatorially symmetric data) the P_1 coefficient of the
  front radius must stay <= 1e-6 eps; in every sphere run the non-spherical part must stay <= 1e-9 relative.
  A run failing its guard reads NOT GRADED (SYMMETRY).
- Domain: 1-D r in [0.6, 2.6]; 2-D r in [0.6, R2], R2 = 1.45 + 1.5 t_end s0 (s0 = initial max |v| + c of the row);
  outer boundary zero-gradient (outside the graded region's domain of dependence by t_end: graded region r <= 1.40
  in 2-D, r <= 1.60 in 1-D, both checked as max signal speed x t_end against the distance, reported).
- Data (BL3 / BL2D1, label a): Pi = Pi_0(a) = tanh(2.5(a-1)) + 0.1 sin(2(a-1)) where a > 1, else 0; velocity
  v = v0(a) grad a with v0(a) = 0.1 cos(1.3(a-1)) + 0.05; sphere a = r; deformed a = r - eps P_l(cos theta). On
  the sphere this is BL3's data exactly. **Off the sphere the velocity is grad Phi(a) (Phi' = v0), i.e. BL2D1's radial
  velocity plus a tangential part of size eps v0 |dP_l/dtheta| / r (<= 0.023 at eps 0.1).** Reason: closure B needs
  irrotational data; both closures get the same data.

## 3. Rows, times, grids

| row | EOS | BL3 T_half (finest) | BL3 T0 (N 3200) | t_end = 1.1 x T0 |
|---|---|---|---|---|
| form b0.8 | blend b = 0.8 | 0.06771 | 0.14116 | 0.15528 |
| form b0.4 | blend b = 0.4 | 0.04488 | 0.10488 | 0.11537 |
| m6 | h = Pi^5 | 0.22821 | 0.30034 | 0.33038 |

- 1-D ladder: dr = 1e-3, 5e-4, 2.5e-4, 1.25e-4 (N = 2000 ... 16000 on [0.6, 2.6]). Convergence uses the last three.
- 2-D: radial ladder dr = 2e-3, 1e-3, 5e-4 at N_theta = 64; angular ladder N_theta = 32, 64, 128 at dr = 1e-3.
  Deformations (BL2D1's): l1 and l2 at eps = 0.1 on both ladders; a second amplitude eps = 0.05 at (dr 1e-3,
  N_theta 64) only (linearity, information). Plus the sphere (eps = 0) at (1e-3, 64).

## 4. Known answers (run and committed BEFORE any graded run). Any failure: lane word NOT DECIDED (KNOWN ANSWER)

Relative L1 errors: e_Pi = int |Pi - Pi_ex| / int |Pi_ex|; e_v = int |v - v_ex| / (max|v_ex| x length) (planar).

- **KA1 (gamma-law Sod).** Isentropic p = Pi^1.4 (h = 3.5 Pi^0.4), Pi_L = 1, Pi_R = 0.125, v = 0, x in [-0.5, 0.5],
  t = 0.2, N = 400, 800, 1600, 3200. A against the classical isentropic exact solution coded from its closed form;
  B against the Lax solution built with B's Hugoniot w^2 = 2 [h][Pi] / (Pi_L + Pi_R) (exists: genuinely nonlinear).
  Pass: finest e_Pi and e_v <= 5e-3, and e(3200) <= 0.8 e(1600), for each closure. Also: A's convex-hull solver
  (KA2 code) equals the closed form's middle state to 1e-8.
- **KA2 (blend, exact Riemann, closure A by the convex-hull / Liu construction).** Lagrangian p-system in
  tau = 1/Pi: a 1-wave from tau_L to tau uses the lower convex envelope of p on [tau_L, tau] if tau > tau_L, the upper
  concave envelope if tau < tau_L; a 2-wave mirror-wise; chords are shocks, contact with the graph rarefactions;
  u jumps by int sqrt(-e') dtau. Problems on b = 0.8: R1 (Pi 0.78 | 0.36, v 0 | 0), R2 (Pi 0.45 | 0.45, v 0.3 | -0.3),
  t = 0.2, x in [-0.5, 0.5]. Pass: at least one of R1, R2 contains a composite wave (shock and rarefaction pieces in
  one family) with an end state inside the band; numerical closure A converges to the exact solution (finest
  e_Pi, e_v <= 1e-2, e(3200) <= 0.8 e(1600)) in both. Closure B on the same problems: a Lax solution is built only if
  every B wave is a Lax shock or a rarefaction on a genuinely nonlinear range; where a wave crosses the band no B
  exact solution is constructed and this is said (information: the numerical B solution is printed against A's
  exact). B is graded (same lines) on R3: m6 EOS, Pi 0.9 | 0.5, v 0 | 0; and R4: blend b 0.8 with q >= 1 only,
  Pi 1.2 | 0.85, v 0.1 | -0.1 (genuinely nonlinear).
- **KA3 (pre-breaking).**
  - (a) My own implementation of BL3's Lagrangian RK4 scheme (written from `bl3.py`, not imported) reproduces BL3's
    recorded D at N = 800, 1600 (relative 1e-6) and T_half at N = 800, 1600 (absolute 1e-9) for form b0.8, form b0.4
    and m6 (bl3.json).
  - (b) The FV solution (both closures) at t = 0.9 t_b (t_b = BL2D3's 0.01559, 0.00951, 0.225545) against that
    Lagrangian scheme at N = 12800 (Eulerian interpolation, r from front + 0.01 to 1.6): relative L1 of Pi and v on
    the 1-D ladder falls (e(finest) <= 0.7 e(previous)) and e(finest) <= 2e-3.
  - (c) m6, the MOC breaking time 0.225545: G = max(-dv/dr) on r <= 1.6 (charged cells) has G(1.25e-4)/G(2.5e-4)
    <= 1.15 at t = 0.9 t_b and >= 1.4 at t = 1.25 t_b (both closures). Form rows: printed, information.
- **KA4 (homologous expansion).** Pi = Pc (1 + H t)^-3, v = H r / (1 + H t), H = 0.5, r in [1, 3], exact boundary
  values, t to 1.5, m6 Pc 0.9 and blend b 0.8 Pc 0.7 (crosses the band), both closures, dr 2e-3 and 1e-3, 1-D
  spherical; and one 2-D run (dr 2e-3, N_theta 32, blend). Pass: max(-dv/dr) < 0 at every output time, the shock
  detector (section 5) finds nothing, max relative error at t = 1.5 <= 1e-3 at dr 1e-3 and smaller than at 2e-3.
- **KA5 (conservation to round-off).** Planar periodic [0, 1], blend b 0.8, Pi = 0.6 + 0.2 sin 2 pi x,
  v = 0.1 sin(2 pi x + 1), N 800, to t = 0.5 (shocks form). Charge drift <= 1e-12 relative (both); A: momentum drift
  <= 1e-12 int|Pi v|; B: int v dx drift <= 1e-12 int|v|. Spherical (BL3 m6 data, dr 1e-3, to t_end): charge with
  the accumulated boundary flux <= 1e-12 relative; A: radial momentum minus the accumulated well-balanced source and
  boundary flux <= 1e-11 relative.
- **2-D known answers.** (i) Sphere = 1-D: for each row and closure on the 2-D domain at (dr 1e-3, N_theta 64)
  against a 1-D run on the same radial grid: max |Pi_2D - Pi_1D| / max Pi and max |v_r,2D - v_1D| / max |v| <= 1e-9
  at t_end, and max |v_theta| <= 1e-12 max |v|. (ii) The 2-D homologous run (KA4). A failure here leaves 1-D graded
  but reads the 2-D part NOT DECIDED (KNOWN ANSWER).

## 5. Graded 1-D quantities (per row and closure, every grid)

- **Weak-solution compression events.** Label from charge: M(r, t) = int_{0.6}^r Pi r'^2 dr' (both closures conserve
  charge), a = M_0^{-1}(M) with M_0(a) = int_1^a Pi_0 a'^2 da'. Compression C(t) = max over cells with
  a in [1.02, 1.5] of Pi / Pi_0(a) (C = 1/J).
  - **T_half_w** = first output time (output every 5e-4, linear interpolation) with C >= 2, and its label.
  - **J <= 0 in a weak solution** is infinite compression, i.e. a concentration. It is declared (CONCENTRATION) only
    if C(t_end) rises by >= 1.6x at each of the last two refinements. Otherwise the reading is "no J <= 0 event by
    t_end", with C(t_end) graded.
- **Shocks.** Per cell d6_i = v_{i-3} - v_{i+3}, d12_i = v_{i-6} - v_{i+6}. Shock cells: d6 >= 0.005 and
  d6 >= 0.75 d12 (the jump is concentrated). Clusters of contiguous shock cells (gap <= 2) in r in [front, 1.6];
  position = d6-weighted centroid; strength Delta_v = max d12 in the cluster; Pi ratio = max/min of Pi at the cluster's
  ends +- 6 cells. The **leading shock** = the largest Delta_v. Graded at t1 = BL3's T_half and t2 = t_end: its
  position r_s, Delta_v, Pi ratio; plus the number of shocks (information).
- **L1 Cauchy.** e_k = int_{front}^{1.6} |Pi_k - Pi_{k+1}| r^2 dr / int Pi r^2 dr (finer averaged onto the coarser
  grid), same for v; at t_end.
- **Boundedness / breakdown flags (each grid):** NaN or Inf; min Pi < -1e-12 max Pi; charged speed > 5 s0
  (vacuum runaway); more than one vacuum/charged transition in r in [0.6, 1.6] (vacuum opens inside the stiff side:
  not single-valued); CONCENTRATION.
- **Third current (information, item 6):** A: energy E = int (Pi v^2/2 + F) dV minus the accumulated boundary energy
  flux, its change relative to E(0); B: the same energy change, and the momentum defect = P(t) - P(0) - the
  accumulated well-balanced source and boundary flux evaluated on B's state each step, relative to int |Pi v| dV.

## 6. 1-D lines and words (per row and closure)

For a scalar Q on the last three grids (Q1, Q2, Q3; dr 5e-4, 2.5e-4, 1.25e-4): d12 = |Q1 - Q2|, d23 = |Q2 - Q3|,
order p = log2(d12/d23), Richardson Q_inf = Q3 + (Q3 - Q2)/(2^p - 1) (p clipped to [0.5, 3]). Q converges iff
d23 <= tol_Q and (d23 <= 0.8 d12 or d23 <= tol_Q / 5). tol: T_half_w 1 % of its value; r_s 0.005; Delta_v 5 %;
Pi ratio 5 %; C(t_end) 5 %; L1 Cauchy: e23 <= 0.8 e12 and e23 <= 0.02.

- **BREAKS DOWN (how)**: any flag on either of the two finest grids (the flag named).
- **CONVERGED WEAK SOLUTION**: no flag and every graded Q converges (T_half_w, the leading shock's r_s, Delta_v and Pi
  ratio at t1 and t2, C(t_end), L1 Cauchy of Pi and v). If T_half_w does not exist on the finest grid it is graded as
  "none" consistently on all three grids, else it does not converge.
- **NOT CONVERGED**: otherwise; the failing Q are listed.

**Closures compared (per row, per Q, finest grid):** MATERIALLY DIFFERENT if |Q_A - Q_B| > 3 max(d23_A, d23_B) and
> tol_Q; else NOT DISTINGUISHED. Reported with the size.

## 7. Graded 2-D quantities, lines and words (per row, closure, deformation l1 / l2 at eps 0.1)

- Front radius r_f(theta) per ray (innermost r with Pi > 1e-6 max Pi, linear interpolation); leading-shock radius
  r_s(theta) per ray (section 5 detector on v_r, r <= 1.40); Legendre coefficients F_l, S_l (l = deformation order)
  by quadrature with weight sin theta d theta; F_l(0) = eps.
- Non-spherical part: A_ns(t) = int_{r <= 1.40} |Pi - <Pi>_theta| dV / int_{r <= 1.40} <Pi>_theta dV;
  growth G_ns = A_ns(t_end) / A_ns(0); G_F = F_l(t_end) / eps; S_l(t_end) / eps.
- Grid-mode index K = int_{r <= 1.40} |Pi_j - (Pi_{j-1} + 2 Pi_j + Pi_{j+1})/4| dV / int Pi dV (interior theta cells),
  at t_end. GRID MODE flag: on the angular ladder K(128)/K(64) >= 0.8 and K(128) >= 1e-4.
- **BREAKS DOWN (how)**: section 5 flags (per ray) on any grid of either ladder's two finest.
- **UNBOUNDED**: G_ns > 100 on any grid, or on either ladder G_ns rises >= 1.5x at both refinements. Blow-up (NaN)
  of a twin counts as unbounded growth.
- **BOUNDED AND CONVERGED**: not the above, no GRID MODE flag, and G_ns (tol 10 %), G_F (tol 0.1), S_l / eps (tol 0.1)
  converge by section 6's rule on BOTH ladders separately.
- **BOUNDED, NOT CONVERGED**: otherwise (failing Q and ladder listed).
- Information: the eps = 0.05 runs (G_ns, G_F against eps 0.1: linear if within 10 %); time series A_ns(t).

**Twins (row form b0.8, l2, eps 0.1, closure A, both ladders):**
- T-EOS: h_twin = h_blend - 0.5 Pi (h' < 0 where f'' < 0.5, an elliptic region; HLL uses sqrt|c^2|). Must read
  UNBOUNDED. If not: 2-D part NOT DECIDED (TWIN BLIND).
- T-GRID: central (non-dissipative, unlimited) theta flux, plus a checkerboard seed 1e-6 Pi (-1)^j in the data. Must
  carry the GRID MODE flag. The control C-SEED (HLL, same seed) must not. If either fails: 2-D part NOT DECIDED
  (TWIN BLIND).

## 8. What is stated at the end (information; changes no gate word)

A PROPOSED L5 wording (at most 6 lines) under each closure; whether the closures differ materially at the record's
scales (section 6 comparison); which closure the action's conservation laws point to, with the size of the third
current (section 5) under each.

## 9. Order, budget, files

- Order: this file alone; then code and known-answer outputs (committed) before any graded run; then graded outputs
  and twins; then RESULT.md. Any change after this commit goes in DEPARTURES.md, each entry committed alone before use.
- Budget: at most 2 processes, `caffeinate -i nice -n 17`, about 5 h wall; `memory_pressure | tail -1` >= 20 % free
  before each heavy stage; free disk checked before each batch (floor as set by the coordinator; see DEPARTURES);
  F/work/ under the cap; only profiles and scalars the grader reads are written; runs are chunked (one job per
  process, one JSON line per finished job) and resumable (a finished job is skipped).
- Files: `shk_core.py` (EOS, scheme), `ka.py` (known answers), `run1d.py`, `run2d.py`, `grade.py`, outputs
  `ka.json/.out`, `parts_1d.jsonl`, `parts_2d.jsonl`, `grade.json/.out`, `RESULT.md`.
