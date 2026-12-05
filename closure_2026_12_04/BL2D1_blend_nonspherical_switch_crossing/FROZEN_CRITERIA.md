# BL2D1 frozen criteria: the nonlinear crossing of a NON-SPHERICAL switch surface by the PN charge-velocity system with the adopted Pi^6 blend

Committed ALONE, before any run that produces a statistic. Departures go only in an append-only `DEPARTURES.md`,
each saying which numbers had been seen. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing. Cold dark energy is a gravitating field component, never a particle. This lane changes no
gate word.

## 0. Inventory and what was seen before this file

- Lane id BL2D1 free: `ls closure_2026_12_04/` shows no BL2D1 folder; `git log --all --oneline | grep -c BL2D1` = 0.
- Read (not edited): `closure_2026_11_06/BL3_blend_3d/` (CRITERIA.md, README.md, bl3.py, bl3.out, parts.jsonl),
  AC21 iter_6 `form.json`, AC22's README and criteria, H2N3 `REVIEW.md` section 6 (which scopes this test: a 2-D
  (r, theta) Lagrangian charge-velocity solver with the blend's f, the C1-C3 ladder, the m5 / m6 count controls and
  a MUTATE twin), H2N1 `FROZEN_CRITERIA.md` (the LINEAR step-2 definition, which explicitly leaves this nonlinear
  question open).
- **Numbers seen before this file (disclosed):** BL3's `parts.jsonl` was re-graded on truncated ladders (no new run)
  to choose this lane's ladder. On BL3's spherical d = 3 data:
  - form v3s b 0.4: C2 (|D2_inf| <= 0.117) fails with top rung 6400 (0.454) and passes only at 12800 (0.1136);
    b 0.8 passes C2 at top rung 6400 (0.028); b 0.2 fails C2 even at 12800 (1.82) and fails sigma_half on
    800-1600-3200 (-0.156). So b 0.2 is not affordable here and is left out (resolution, stated now).
  - On the three-rung event ladder 800 / 1600 / 3200: sigma_half / sigma_0 = -0.099 / -0.083 (b 0.4),
    -0.036 / -0.043 (b 0.8), -0.006 / -0.016 (m6), -0.505 / -0.501 (v3s max form). So BL3's crossing lines
    (sigma_half >= -0.15, sigma_0 > -0.35; collapse <= -0.35) separate the members on this ladder in spherical
    symmetry.
  - m5's D3 jump is converged by 3200 (-12.63 ... -12.68).
- Before this file a timing benchmark of the force routine `acc()` on initial data (no time step, no statistic) was
  allowed; its only use is the compute plan in section 6. Result: 1.4 ms (N 800 E window), 22 ms (3200 E),
  66 ms (6400 D, N_theta 256), 67 ms (12800 D, N_theta 256) per force call; peak RSS 0.09-0.44 GB. Estimate: D
  ladder about 70 min, E ladder about 30 min, all 24 D jobs and 12 x 3 E jobs.

## 1. The system (BL3's, unchanged, now axisymmetric in (r, theta))

- PN charge-velocity system with the transverse switch, stiffness-only harness (AC20 / AC21 / AC22 / BL3):
  Lagrangian labels (a, alpha); charge per cell conserved, Pi = m / Vol; enthalpy h = F'(Pi) (as BL3: the
  function `hfun`); acceleration a = -grad h; cells with initial Pi <= 0 carry h = 0 (the soft side; ballistic).
- Members:
  - **Adopted Pi^6 blend** (AC21 iter_6 `form.json`, h = b f'(Pi / b)), at the two stand-in b values BL3 used that
    this ladder can resolve: **b = 0.8** (graded, primary) and **b = 0.4** (graded; known to be marginal on C2 at
    the top rung even in spherical symmetry, see section 0).
  - **Control the record says is ill-posed:** v3s's raw max form h = Pi (BL3 / AC22 / AC16 N3b collapse,
    sigma = -0.50).
  - Count rows (BL3's): n3 (h = Pi^2), m4 (h = Pi^3), **m5 (h = Pi^4, F ~ Pi^5, the d = 3 boundary, must fail
    C3)**, **m6 (h = Pi^5, F ~ Pi^6 pure, must pass)**.
  - **Planted-error twin:** `twin_b0.8`, h = 0.8 f'(Pi / 0.8) + Pi^4: the adopted blend with its order near
    Pi = 0 lowered to the boundary case m = 5. It must FAIL C3 in every geometry.
- Geometry: the switch is the label surface a = 1. Initial positions r = a + eps P_l(cos alpha), theta = alpha;
  so the switch sits on **r = 1 + eps P_l(cos theta)**, with
  - `sph`: eps = 0 (the known-answer geometry, BL3's sphere);
  - `l1`: eps = 0.1, l = 1 (to first order in eps a displaced sphere; non-spherical at order eps^2);
  - `l2`: eps = 0.1, l = 2 (a genuine quadrupole deformation; the normal tilts from radial by up to 8.5 deg).
- Data (BL3's v3s data, in the label coordinate): Pi_0 = tanh(2.5 (a - 1)) + 0.1 sin(2 (a - 1)); velocity
  v_0 = (0.1 cos(1.3 (a - 1)) + 0.05) e_r (radial, not normal; smooth, so it carries no jump).
- Footing: the test does not involve a0 (dimensionless stiffness harness, b is a ratio to the data's charge
  scale). It is **footing-independent**; the word applies to both footings identically and pools nothing.

## 2. Scheme

- Logically rectangular Lagrangian mesh in (a, alpha), alpha in [0, pi] (both poles are axis; no equatorial
  symmetry assumed). Nodes carry (R, Z) = (rho, z) and velocity; cells carry charge m and the axisymmetric volume
  Vol = int rho dA (2 pi dropped) of the straight-edged quad.
- Nodal gradient: grad h = J^-T (h_a, h_alpha), with h_a, h_alpha the two-cell averaged differences of the cell
  h and J = [X_a, X_alpha] by centred differences of node positions; mirror ghost cells and nodes across the axis.
  At eps = 0 this reduces, in exact arithmetic, to BL3's d = 3 scheme a_i = -(h_{i+1/2} - h_{i-1/2}) /
  (0.5 (X_{i+1} - X_{i-1})) on every ray, with Pi_c = Pi_0 (a_{i+1}^3 - a_i^3) / (X_{i+1}^3 - X_i^3).
- Time: RK4, dt = 0.1 da, the first t_meas = 0.01 hit exactly (BL3's code path). Labels: BL3's
  `linspace(0.25, 3.25, N + 1)` restricted to a window; radial boundary nodes free (zero force), as BL3.
- Two run kinds (both exact restrictions of BL3's domain for what they measure):
  - **D runs** (jump statistics, stop at t_meas): labels [0.5, 1.5]. RK4's numerical domain of dependence over
    t_meas is 4 nodes per step x 0.1 / da steps = 0.4 in label, so the statistics at a = 1 are unaffected by the
    window.
  - **E runs** (crossing events, to the first J <= 0 event or t_max = 0.5): labels [0.5, 2.5]. The soft side is
    ballistic, so the inner cut at 0.5 is exact; the outer cut at 2.5 is checked by the known-answer comparison of
    the event times with BL3 (section 4).
- Ladders (rung = BL3's N, da = 3 / N; N_theta cells in alpha):
  - D ladder: N = 800, 1600, 3200, 6400, 12800 with N_theta = 32, 64, 128, 256, 256 (alpha refined with a up to
    6400; the top rung refines a only).
  - E ladder: N = 800, 1600, 3200 with N_theta = 32, 64, 128 (both refined).
- Rows run: D runs for every row in every geometry (8 rows x 3 geometries); E runs for form_b0.8, form_b0.4, m6
  and v3smax in every geometry.

## 3. Statistics

- **Per ray**, at the switch node (a = 1, alpha_j), in the local frame at t_meas: n = the unit normal to the label
  line a = 1 (from the centred tangent X(i0, j+1) - X(i0, j-1)), s = (X - X(i0, j)).n along the ray's nodes,
  u_n = V.n. D, D2, D3, D4 = BL3's one-sided polynomial jumps of u_n in s with BL3's stencils (4, 8, 12, 16 cells
  each side; factors 1, 2, 6, 24), all fitted in s shifted to the switch node. The leading order of the jump is set
  by the normal profile; along a line transverse to the surface the first non-zero jump of the k-th line derivative
  equals the normal one, so the tilt of the ray does not lower the order. Report only: Dt, D2t (same for the
  tangential component u_t).
- **Sample rays:** the 33 rays alpha = k pi / 32, k = 0..32 (both axis rays included), present on every rung.
- Per ray and row: D_inf = 2 D(Nmax) - D(Nmax / 2), p = log2 |D(N3) - D(N4)| / |D(N4) - D(N5)| over the last three
  rungs, r = |D(Nmax/2)| / |D(Nmax)|; D2_inf, r2; D3_inf, r3 likewise (BL3's definitions).
- **Events (global over the near cells |a - 1| < 0.5, all alpha):** J = Vol / Vol_0; T_half = first t with
  some J <= 1/2, T0 = first t with some J <= 0 (None if not by t_max = 0.5); location (a, alpha cell) reported.
  sigma_half, sigma_0 = log-log slopes of T against N over the three E rungs. Report only: T_tangle, the first t a
  corner triangle of a near cell inverts.
- **Analytic yardsticks per ray** (short-time leading order, a = -d_n h): with s_n = 2.7 |grad a| at the switch at
  t = 0, |grad a| = sqrt(1 + (delta'(theta) / (1 + delta))^2), delta = eps P_l(cos theta):
  m5's D3 = -t_meas 24 s_n^4 (sphere: -12.75); m4's D2 = -t_meas 6 s_n^3 (sphere: -1.181).

## 4. Known answers (run FIRST, outputs committed before any deformed run); fail -> NOT DECIDED (KNOWN ANSWER FAILED)

On `sph` (eps = 0):
- **KA-a reproduction of BL3:** for rows m4, m5, m6, n3, v3smax, form_b0.4, form_b0.8 (BL3's control_m4,
  count_m5, count_m6, control_n3, control_v3s, form_v3s_b0.4, form_v3s_b0.8) at every common rung, every sample
  ray: |D - D_BL3|, |D2 - D2_BL3|, |D3 - D3_BL3| each <= max(1e-3 x |BL3 value|, 1e-4 x the yardstick
  (0.138 for D, 1.173 for D2, 12.68 for D3)); E rows: T_half and T0 equal to BL3's within 2 dt of that rung.
  The spread of each statistic across the 33 rays is reported (symmetry check).
- **KA-b BL3's verdicts on this ladder:** m5 passes C1 (jump and order) and C2 and holds a finite D3 (r3 in
  [0.8, 1.25], |D3_inf| >= 0.5 |D3(Nmax)|, D3_inf within 15 % of -12.75); m6 passes C1 (jump, order, crossing), C2,
  C3; n3 holds its kink (r in [0.9, 1.1]); m4 holds a finite D2 (r2 in [0.8, 1.25]); v3smax collapses
  (sigma_half <= -0.35 or sigma_0 <= -0.35); form_b0.8 passes C1, C2, C3; twin_b0.8 FAILS C3.
  form_b0.4 is graded and reported on `sph` but is not part of the KA (marginal C2 at 12800, section 0); if it
  fails a line on `sph`, it is NOT GRADED in the deformed geometries (reported only).

## 5. Lines and words (deformed geometries l1, l2, each separately)

- Yardsticks are the same geometry's same-ray controls: C1: |D_inf| <= 0.1 |D_n3(Nmax)|, and p >= 0.8 or
  |D(Nmax)| <= 1e-6, and the crossing: sigma_half >= -0.15 or no half event, sigma_0 > -0.35 or no zero event.
  C2: |D2_inf| <= 0.1 |D2_inf(m4)|. C3: |D3_inf| <= 0.1 |D3_inf(m5)|. A row passes a line when it passes at all
  33 rays.
- Controls per geometry (all must hold, else that geometry reads NOT DECIDED (CONTROL)): n3 kink r in [0.9, 1.1]
  and |D_inf| >= 0.5 |D(Nmax)| at every ray; m4 C1 jump-and-order and finite D2 (r2 in [0.8, 1.25],
  |D2_inf| >= 0.5 |D2(Nmax)|) at every ray; m5 C1 jump-and-order, C2, finite D3 (r3 in [0.8, 1.25],
  |D3_inf| >= 0.5 |D3(Nmax)|, D3_inf within 15 % of that ray's analytic yardstick) at every ray; m6 passes C1
  (with crossing), C2, C3; v3smax collapses (sigma_half <= -0.35 or sigma_0 <= -0.35).
- Twin: twin_b0.8 graded by the form-row C3 line must FAIL in each geometry; if it passes, NOT DECIDED (BLIND).
- A graded form row (form_b0.8; form_b0.4 if it passed on `sph`) that misses a line in a deformed geometry while
  KA and the controls hold:
  - if the miss has the smooth-form convergence signature on that ray (C1 jump: p >= 0.8; C2: r2 in [3.6, 4.4];
    C3: r3 in [1.8, 2.2]; crossing: none, a crossing miss has no such escape) -> NOT DECIDED (CONVERGENCE),
    with the rung that would decide it estimated from the observed order;
  - otherwise (a finite jump r near 1, a diverging statistic r < 0.9, or a collapsing event) -> **ILL-POSED**
    (geometry l, row, line, ray, rung).
- **Words:**
  - `WELL-POSED ON THE LADDER (l = 1, 2)`: KA holds, controls and twin bite in l1 and l2, and form_b0.8 (and
    form_b0.4 where graded) passes C1, C2, C3 at every ray in both l1 and l2.
  - `ILL-POSED` (which geometry / mode, row, line, rung): as above, reported at the top, plainly.
  - `NOT DECIDED` (why): KNOWN ANSWER FAILED, CONTROL, BLIND, CONVERGENCE, or COMPUTE (a run that could not be made
    to fit section 6; the exact run that would decide is named).
  - A per-geometry reading is given for l1 and l2 separately; the lane's word is the conjunction.

## 6. Compute (strict)

- One process at a time: `caffeinate -i nice -n 17 python3 -I -B bl2d1.py job KIND ROW GEOM N`. Memory target
  < 1.5 GB; each invocation stops after 13 min wall (checkpoint in `work/`, resumed by rerunning the same job);
  whole lane < 2 h compute. `sysctl -n vm.swapusage` checked before each batch; if used > 3,300 M, wait.
- If the planned ladder cannot fit, rungs are dropped from the top in this order, each drop logged in
  DEPARTURES.md before the affected grade is read: D 12800 rung (then form_b0.4 is reported only), then the
  E 3200 rung for m6 (m6's crossing graded on two rungs is NOT allowed: m6 then reads NOT DECIDED (COMPUTE)).
- Outputs: `parts_D.jsonl`, `parts_E.jsonl` (one line per job), `bl2d1_grade.json` / `.out`, `RESULT.md`;
  checkpoints in `work/` (git-ignored).

## 7. Not covered (stated now)

Finite time (t <= 0.5), local in time; one amplitude eps = 0.1; l = 1, 2 only; axisymmetry only (no m != 0
azimuthal modes); PN stiffness-only system; transverse data of one shape; shocks and soft-side folds untouched; the
dimension count m > d + 2 itself stays AC21's analytic map; the ladder is short (D to 12800, E to 3200) compared
with BL3's 51200.
