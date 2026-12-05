# FMC5 frozen criteria: keep-out keys, health and hysteresis (POST HOC, information only)

- **Committed alone,** before any script of this lane and before any number it forms.
- **Id.** `ls closure_2026_12_05/` showed no folder starting `FMC5_`, so this lane is FMC5.
- **POST HOC, information only.** v_b reuses rule 6's v*(0), which was built to sort the same systems; FMC1 and FMC2 are
  already on the record (FMC2 found v0's |A| key ghost-signed above z = 0.0097 and the zero-charge law-clock geodesic
  at linear order). Every header of this lane says POST HOC.
- **Programme.** Form C (owner decision `closure_2026_12_05/OWNER_DECISION_2026-12-05_BUILD_FORM_C.md`). Form B stays
  adopted, with rules 1-6 and P9. Form C adopts nothing. A candidate is never a result.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2. The cold
  field sigma is a field, never a particle. No download.

## 0. Common inputs (fixed here)

- Constants as FMC1 (`fmc1.py`): G 6.6743e-11, Msun 1.98847e30, Mpc 3.0857e22, H0 = 67.4 km/s/Mpc, Omega_m = 0.3153,
  Omega_Lambda = 0.6847, X = 5.41. Cold share Omega_s = Omega_m X / (1 + X); baryons Omega_m / (1 + X). Radiation
  enters only Part 3 (Omega_r h^2 = 4.15e-5 x 1.6913, stated).
- K = 4 pi G. v_b = v*(0) = a0 / (10 (1 + X) H0) = 668.5 / 807.9 km/s per footing.
- The law sector (PAPER70 eq. (A)): P.A - W(K|P|) - gamma_L F(Pi) + lambda n.P, W(p) = (a0^2 / K)[-p/a0 - ln(1 - p/a0)].
  Health is read unscreened (gamma_L = 0, AKD1's label-setting reading R1); the screened coefficient is reported.
- The law-clock: I0 = 0, Q-bar = 1, P-bar = 0, dust stiffness mu_K = 0.1 per Mpc (FMC1 section 1).
- Shapes: S2(y) = y^2 / (1 + y^2) (FMC1's), S4(y) = y^4 / (1 + y^4) (flat at zero), Sth(y) = (y - 1)^2 / (1 + (y - 1)^2)
  for y > 1 and 0 below (a threshold shape), and, for Part 2 only, the log wall U = -(v_b^2 / 2) ln(1 - p / a0).
- R := 4 pi G rho_s v_b^2 / s_b^2 (s_b = a_b in Part 1, p_b in Part 2), rho_s-bar(z) = Omega_s rho_crit (1 + z)^3 at the
  cosmic mean.

## 1. Part 1: FMC1's |A| key against the record's health line

**Derivation (sympy, from the action).**
- Unitary gauge of the law-clock (tau = t), metric lapse N = 1 + alpha(x). Q = 1/N and A_i = d_i ln N are computed from
  the metric (not assumed).
- P is eliminated from P.A - W(K|P|) symbolically (stationary point at small |P|), giving the law's quadratic term.
- -sqrt(-g) rho_s U(|A|) is expanded to second order about A = 0 with rho_s-bar constant.
- Output: the clock's quadratic Lagrangian c_alpha alpha^2 + c_A |grad alpha|^2, each coefficient with its sign and size.
- Decoupling limit (AKD1's KA4 route): tau = t + pi on Minkowski, the inertia I(k) = coefficient of pi-dot^2 at
  wavenumber k. Its zero k_0 and the sign above it are printed.
- AEK1's spin-0 coefficient K_0 = 2C / (2 - C), with C = u's total |a|^2 coefficient in AEK1's units (law = 2), is
  evaluated (reported).
- Second route: FMC2's bracket mu_K^2 + (1 - kappa_U) k^2 / a^2 and kappa_U(0) = 0.9715 must equal this lane's
  coefficients to 1e-12 (a check, KA1).

**Weights.**
- AKD1's weight (AKD1 RESULT lines 8-11; AEK1 FROZEN_CRITERIA line 55): R = (the key's negative |A|^2 coefficient) /
  (the law's +1/(2K)). For S2, R = 4 pi G rho_s v_b^2 / a_b^2. The lane states whether I0 = 0 changes the definition.
- AEK1's shape-free mean-value weight for shapes flat at zero (AEK1 RESULT lines 53-54): W := the largest transverse
  weight K rho_s U'(A) / A x (1 + A / a0) over A, at the cosmic mean. Its shape-free lower bound for any U that reaches
  half its height at A_half: W >= K rho_s v_b^2 / (4 A_half^2) (mean value theorem; derived in the script and checked
  numerically on S2, S4, Sth).

**Words, per a_b in {a0/1000, a0/100, a0/10} and shape in {S2, S4, Sth}, at z = 3400, 1100, 10, 3, 0, per footing:**
- **R line:** CLOSED BY THE RECORD'S LINE if R(z) > 1 at the cosmic mean; NOT CLOSED otherwise. (S4 and Sth have
  R = 0 identically at quadratic order about FRW.)
- **W line (S4, Sth):** CLOSED BY THE RECORD'S LINE if W(z) > 1 at the cosmic mean; NOT CLOSED otherwise.
- AEK1's own frozen line uses z 3400 or 1100; the other three redshifts are information.

## 2. Part 2: the polarization key

Candidate S_bar' = -Int sqrt(-g) rho_s U(K|P| / p_b scale): U = (v_b^2 / 2) S(p / p_b), p = K|P|, p_b in {a0/1000,
a0/100, a0/10, a0} (a0/100 primary; a0/1000 added here because Part 1's arithmetic puts the web line near it), shapes
S2, S4 and the log wall.

**Computed (sympy where symbolic):**
1. The modified P equation |A| = K [W'(p) + rho_s U'(p)] =: A(p), and the effective law mu_eff = g_N / g with g = g_N + p
   for a standing clock (A = g). Its small-acceleration floor (expected R / (1 + R) for S2; to be confirmed or corrected
   by sympy), and the curve mu_eff(|A| / a0; rho_s) on a grid.
2. Convexity: A'(p) = K [W'' + rho_s U''] > 0. The critical R_c above which A(p) is non-monotone (two healthy branches
   and a descending one), per shape and p_b.
3. Quadratic form about FRW (A = 0, P = 0): the clock's |A|^2 coefficient after eliminating P, AKD1's weight for this
   key, the inertia I(k) at the five redshifts, and AEK1's K_0.
4. Quadratic form about a static galaxy (point baryonic mass M_b = 1e8 ... 1e12 Msun; standing clock, A = g), with and
   without cold field: longitudinal coefficient 1 / (K A'(p)) and transverse p / (K A), signs on the occupied branch.
   "With cold field" = a singular isothermal cold profile holding 5.41 M_b inside the layout's r_ta (FMC1's `radii()`);
   "without" = rho_s = 0.
5. The force on the cold field, -dU/dr, against the law's g, as a function of radius, with and without cold field,
   M_b = 1e8 ... 1e12, each footing; the radius where U reaches half height.
6. Back-reaction on the law: with rho_s = 0 the P equation must equal the law exactly (sympy); at a boundary where
   rho_s jumps from 0 to the SIS value, mu_eff on each side.

**Word, per footing, per (shape, p_b):**
- **HEALTHY ON BOTH BACKGROUNDS** if (a) I(k) > 0 for every sub-horizon k at z = 3400, 1100, 10, 3, 0 and AEK1's K_0 is
  not negative, and (b) on every static galaxy of item 4 every coefficient is > 0 on the occupied branch. A static
  solution may jump in p between two branches with A'(p) > 0 (the two-phase boundary); such jumps are listed and are
  not counted as unhealthy.
- **UNHEALTHY (where)** otherwise, naming the background, radius and z.

## 3. Part 3: the web and the early universe with a polarization key (worst case)

- Worst case: the clock stands everywhere on sub-horizon scales (A = grad Phi_N), although FMC2 found the zero-charge
  clock geodesic on the linear web. The linear response about A = 0 is G_eff / G = 1 / mu_eff(0) = 1 + 1/R(z) for S2 and
  S4 has the law's pole (no regularisation: reported as infinite); the log wall has a dead zone (law off below
  K rho_s v_b^2 / (2 a0): G_eff = G at linear order).
- Linear growth: delta'' + (2 + dlnH/dlna) delta' = (3/2) Omega_src(a) (G_eff / G) delta in ln a, from z = 1e4 (cold
  field only as the source above z = 1100, all matter below; radiation in H) to z = 0, against the same equation with
  G_eff = G. Worst-case G_eff is scale-free, so the three record web scales k = 0.03, 0.1, 0.3 h/Mpc (AEK1
  FROZEN_CRITERIA line 44: lenient, primary, strict) carry the same number; the lane says so.
- **Numeric line (the record's own web line, AEK1 FROZEN_CRITERIA line 44, AEK1 RESULT line 92):** p / g_N <= L_web =
  0.03677 (both footings) at z = 0.25. For a standing clock p / g_N = G_eff / G - 1.
- **Word per footing and p_b:** WEB AT REFERENCE if p / g_N <= 0.03677 at z = 0.25; WEB CHANGED BY (factor) otherwise,
  the factor = (p / g_N) / L_web, with the growth ratio D(0) / D_ref(0) and D(1100) / D_ref(1100) printed beside it.
- Information (not a word): the largest p_b that meets the line.

## 4. Part 4: hysteresis, which phase a system ends in

**Model (spherical, Newtonian with Lambda, physical radius r).**
- Cold field: collisionless spherical shells (why: the cold field is P9's pure dust, mu_s = 1e9 per Mpc, so its pressure
  is negligible and, below the field's single-stream limit, shells are the standard collisionless proxy; W-C2's
  multistream question is shared with form B and not settled here). Each shell carries specific angular momentum
  L = sqrt(0.2 G M r_ta,est) (pericentre about 0.1 of its turnaround radius) to avoid the radial singularity (stated).
- Repeat case (pressureless fluid): the same run with sticky shells (crossing shells merge, momentum conserved) for
  M_b = 1e10 at (v*, a0/100) on each footing.
- Baryons: separate shells with the same initial perturbation. Shells inside the system's Lagrangian mass
  M_sys = (1 + X) M_b are captured on first reaching r < 0.25 r_ta,own (after turnaround) into a central Hernquist
  profile of scale a_h = 0.3 r_M (r_M = sqrt(G M_b / a0)). Outer baryon shells stay collisionless. Baryons do not feel U.
- Initial conditions: z_i = 30, Hubble flow with the growing mode. Linear overdensity extrapolated to z = 0
  (reference growth, D(0) = 1): delta_L(M) = 1.686 / D(z_c) x (M / M_sys)^(-1/3), with M the enclosed Lagrangian mass;
  shell radius and velocity from the growing mode (r = x a (1 - delta_i / 3), v = H r (1 - f delta_i / 3)).
  Collapse redshift of the system's shell z_c (stated, not fitted): 1e8: 6, 1e9: 5, 1e10: 4, 1e11: 3, 1e12: 2,
  group: 1, cluster: 0.5. Shells span M from 1e-3 M_sys to the mass with delta_L = 0.5.
- The clock stands (assumption, as the brief states): A = the peculiar field g_pec = -G [M(<r) - M-bar(<r)] / r^2
  (the homogeneous background is geodesic, A = 0 there). P is slaved to A: f(p) := A(p) - p = |g_N,pec|, with
  A(p) = a0 p / (a0 - p) + K rho_s(r) U'(p) (Part 2's equation; rho_s from the cold shells on a log radial grid, the
  cosmic mean beyond the outermost shell). Gravity on every shell: Newton (baryons + cold shells) + Lambda r / 3 +
  phantom p along g_N,pec + L^2 / r^3.
- **Hysteresis rule.** Where f(p) is non-monotone, p stays on the branch it occupied at the previous step at that radius
  bin; it jumps only when that branch ceases to exist. Initial branch: the root continuous from p = 0 (the FRW state).
- Cold-field force: -grad U(p(r)), applied as an exact energy step: a shell moving from U1 to U2 keeps
  v_r^2 / 2 + U fixed, and is reflected (v_r -> -v_r, position kept) if v_r^2 / 2 < U2 - U1.
- Grid: each footing; systems M_b = 1e8, 1e9, 1e10, 1e11, 1e12, a group (the median of FMC1's 20 Lovisari Mgas500
  masses, as FMC1's loader reads them) and a cluster (the median of FMC1's 12 X-COP M_b); v_b in {1, 1.5, 2} x v*(0);
  p_b in {a0/1000, a0/100, a0/10, a0} with S2; the log wall at v_b in {1, 1.5, 2} x v*(0).
- Radii: R_3 from FMC1's `radii()` (rule-6 layout node, z = 0; fallbacks counted), and 100 kpc.

**Outputs per run at z = 0:** cold mass inside 100 kpc and inside R_3; phi = M_cold(< R_3) / (X M_b);
nu = p(R_3) / p_law(R_3) (p_law the law's phantom at the same g_N with rho_s = 0); the phase; the snapshot redshift after
which the phase never changed ("set at").

**Phase lines (frozen):** LAW PHASE if phi <= 0.10 and nu >= 0.5; COLD PHASE if phi >= 0.5 and nu <= 0.1; MIXED
otherwise. Snapshots at z = 10, 8, 6, 5, 4, 3, 2.5, 2, 1.5, 1, 0.75, 0.5, 0.25, 0.

**Known answers (before any graded run; any failure = NO VERDICT for Part 4, would-be words printed):**
- KA-U0: v_b = 0 (no key; the law on everywhere) gives a cold halo: phi >= 0.5 for every system on each footing; the
  cold-to-baryon mass ratio inside R_3, 100 kpc and the radius enclosing M_sys is printed against 5.41.
- KA-wall: the |A|-key mode (U(|g_pec|) with a_b = a0/100, law unmodified) at v_b = 10 v*(0) empties M_b = 1e10 and the
  cluster: phi <= 0.05 for both.
- KA-E: a test shell in a static point-mass potential with a step U: energy conserved to 1e-6 (relative) across the
  step when E is above it; reflected with no penetration when below.
- KA-node: R_3 for one mass equals FMC1's `radii()` to 1e-12.

**Twins (must bite):**
- T-sign: the cold field's force from U reversed (attractive), |A|-key mode, v*(0), a0/100, M_b = 1e10: the cold mass
  inside R_3 must exceed the KA-U0 run's.
- T-AKEY: the |A| key of Part 1 in place of the |P| key at v*(0), a0/100 must reproduce FMC1's sorting where FMC1
  computed it: the five galaxies phi <= 0.10, the group and the cluster phi >= 0.5.

**Sorting table and Part 4 word, per footing and (v_b, p_b, shape):** RIGHT PHASES if all five galaxies read LAW PHASE,
the cluster reads COLD PHASE, and the group reads MIXED or COLD PHASE (the record's groups hold part of their share:
f 0.9-3.5 of 5.41); WRONG PHASES (naming the classes) otherwise. Beside the record's measured content per class (FMC1
Part C's sources: galaxies none, groups f 0.9-3.5, clusters f 4.2 / 3.8).

If Part 4 cannot fit the compute budget, the grid is cut in a DEPARTURES.md entry committed before the affected runs,
keeping M_b = 1e10 and 1e11, the group and the cluster.

## 5. Overall word for the polarization key, per footing

- **CANDIDATE** if one (v_b, p_b, shape) is HEALTHY ON BOTH BACKGROUNDS (Part 2), WEB AT REFERENCE (Part 3) and
  RIGHT PHASES (Part 4).
- **EMPTY** otherwise, naming the first part (2, then 3, then 4) that no grid point passes.
- If it fails on hysteresis: a statement of what the history would have to be for the law phase to be selected
  (computed from the branch condition of Part 2, not fitted).

## 6. Order of work and review

- This file alone; then derivations, code and known answers; then graded outputs and twins; then RESULT.md. Every
  change after this commit goes in an append-only DEPARTURES.md, each entry committed alone before it is used.
- Verify against the construction as hard as for it: the twins and the KA lines above, plus an SI hand check of R(0)
  and of mu_eff's floor in RESULT.md.
