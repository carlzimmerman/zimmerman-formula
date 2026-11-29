# QSG3 FROZEN CRITERIA: can the clock's central fold seed a black hole? (2026-11-19)

Written before any script or graded number; sealed in SEAL.md (sha256 and time). Later changes go in AMENDMENT_A#.md,
disclosed, before the numbers they affect. Untracked lane: nothing is added, committed or pushed.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate (H-FOLD is post hoc and new).
Say "the clock" or "cold dark energy"; no particle claims. Footings canonical / alt, never pooled.

## 0. Question

H-FOLD: in action (A) a cold clock falls onto a baryon core like test particles and folds at the centre (COL1). Does the
clock charge focused at that fold collapse into a black hole (a direct-collapse channel LCDM's collisionless particles
lack), heavy and early enough for A2744-QSO1 (z 7.04, 10^6.9 / 10^7.3 / 10^7.7 Msun), and without overproducing holes?

## 1. What the record settles (read before design)

- COL1 (`fable52_push/COL1_clock_collapse/RESULT.md`): with the law on the clock's own gravity is cancelled below 1/mu_K;
  inside a softened baryon core every cold shell reaches r = 0 together, 0.063-0.154 Gyr after the mass appears (test-shell
  check `col1_focus_check.out`: 0.1533 / 0.0824 / 0.0712 / 0.0633 Gyr at log M_b 9.4 / 10.45 / 10.7 / 10.9, both
  footings); the equations give no answer beyond it; the flux-cap wall r_w = sqrt(G m / a0) of the innermost shells is tiny
  because they enclose tiny charge.
- X14 / COL1 shell equation (law-dominated limit): r'' = -g_b(r,t) - G M_X / r^2 + (background) + U(G m_pol / r^2),
  U(y) = a0 y / (a0 - |y|), m_pol = M_X - (4 pi/3) nbar(t) r^3; K P = a0 A / (a0 + |A|), so |K P| < a0 at every point.
  Charge N = mu_K^2 h / K + div P; dust energy density mu_K^2 h^2 / (2K) (an n = 1 polytrope, P = K N^2 / (2 mu_K^2)).
- EB1 / EB1b, QX3 (`early_bh_2026_11_06/TASKS.md`): under the record's web rule R1 no seed- or galaxy-mass baryon clump
  collapses before z ~ 0.5; early collapse needs a sector the action lacks. So every system below is ASSUMED to collapse
  (CDM-like peak statistics of the cold-share spectrum: the most favourable reading). Stated as a condition, never tested.
- FB1, MK1: no single mu_K serves CMB, clusters and galaxies; the brief's brackets are used as given.

## 2. Seen before freezing (design-time arithmetic, disclosed; none is a graded number)

1. Flux-cap theorem (Gauss on |K P| < a0): the polarization charge inside ANY closed surface S is at most a0 |S| / (4 pi G);
   for a sphere, a0 r^2 / G, about 670 Msun/pc^2 x r^2 (canonical); its compactness G m / (r c^2) is at most a0 r / c^2, so
   it fits inside its own Schwarzschild radius only for m >= c^4 / (4 G a0), of order 1e23 Msun.
2. The dust part's pressure (n = 1, Gamma = 2) with an energy ceiling; same order-of-magnitude conclusion at the hole scale.
3. Naive (test-particle) spherical focus in a core with density rho_c (1 + b r^2): the mass inside r at the focus time
   grows like r (compactness independent of r, of order (rho_clock / rho_core)(v_c / c)^2); only an exactly uniform core
   gives a point focus (Oppenheimer-Snyder-like).
4. Idealized seed fraction for a uniform core of radius s R_178: f = (Omega_d / Omega_b) s^3 / 178, about 0.03 s^3.
5. Triaxial uniform core: the focus is a sheet then a line; a point focus needs eigenvalue spread below ~ r_cap / R; the
   BBKS e(e^2 - p^2) measure (FROM MEMORY) makes P(e < eps) of order eps^5.
6. Literature inputs read on 2026-11-19 from arXiv abstract pages (PROVISIONAL), section 6.

## 3. Setups (frozen)

- a0 from `a0kit.footings()` (canonical / alt). Cosmology per footing from
  `closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_<footing>_cold.json` (h, omega_b, omega_c = the cold share, lnA,
  n_s); flat, Omega_L = 1 - Omega_m, radiation neglected (about 1 % of matter at z 30; disclosed).
- Systems: baryon core M_b = 1e5, 1e6, 1e7, 1e8, 1e9 Msun; appearance epoch z_c = 10, 15, 20, 30; core radius
  r_b = s R_178(M_b / f_b, z_c), s = 1 (uncooled), 0.1, 0.03 (cooled / spin-supported), R_178 = [3 M / (4 pi 178
  rho_m(z_c))]^(1/3), f_b = omega_b / (omega_b + omega_c).
- Core profiles: U uniform (exactly harmonic; idealized), P Plummer of scale r_b (COL1's softened point mass), B the BBKS
  mean profile of a nu-sigma Gaussian-filtered peak of M_h = M_b / f_b, collapsed shell by shell (each shell freezes at
  178 rho_m of its own collapse epoch, scaled by s), with nu = delta_c / (sigma_0(M_h) D(z_c)) (rows outside 2 <= nu <= 4 are
  flagged, not dropped). Spectrum: BBKS transfer function with Sugiyama's shape parameter (FROM MEMORY), normalised by A_s
  of the fit file. Growth D(a) of the flat background, D = a in the matter era.
- Clock: uniform at its FRW mean, in Hubble flow at z_c; the core ramps on (smoothstep) over its free-fall time
  (pi/2) sqrt(r_b^3 / (2 G M_b)); background terms as COL1 (uniform baryons, the clock's mean, Lambda).
- mu_K brackets (per Mpc, physical): 0.1, 1, 198, 2.512e4. The test-particle (law-dominated) reading needs mu_K r_b << 1;
  where mu_K r_b > 0.3 the naive capture is not computed and only the ceiling of section 3b counts.
- Versions:
  - V-naive = H-FOLD as stated: test particles, U(y) -> y (no flux cap), no dust pressure. Reported; never label-setting.
  - V-action = action (A): delivered mass = min(V-naive capture, ceiling C(r)), C(r) = a0 r^2 / G + M_d,ceil(r) with
    M_d,ceil(r) = min[ sqrt(2 mu_K^2 V(r) E / K), M_inf ], V = (4 pi / 3) r^3, E = M_inf e_max, M_inf = (omega_c / omega_b)
    M_b (all clock charge of the baryons' Lagrangian volume), e_max = |Phi_b(0)| + G M_inf / r_b (generous).
    Labels come from V-action only.
- Capture: r_cap = 1 pc and 0.01 pc (reported masses), and the HOLE criterion: some r with G M(<r) / (r c^2) >= 1/2
  (N_S = 1, primary) or >= 5e-4 (N_S = 1e3, generous bracket), with M(<r) >= 1e4 Msun. Nothing in action (A) removes
  infall energy (COL1), so a clump held at 1 pc does not proceed to a hole within action (A).

## 4. Tasks

- T1 (spherical, `qsg3_focus.py`): per system, profile, footing: naive focus time; clock mass in the harmonic region;
  V-naive and V-action masses inside 1 pc, 0.01 pc; the largest compactness; M_crit (smallest mass that could sit inside
  its own N_S Schwarzschild radius under the ceiling) against M_inf. The anharmonic focus uses r = A f(t) + A^3 g(t)
  (variational equations), so M(<r, t_f) = (4 pi / 3) rho_clock r / |g(t_f)|.
- T2 (non-sphericity, `qsg3_shape.py`): peaks sampled from the joint Gaussian (delta, density Hessian, tidal tensor) with
  gamma, sigma_j of the filtered spectrum, conditioned on delta = nu sigma_0, Hessian negative definite, weight |det H|
  (BBKS peak weighting). Core = homogeneous ellipsoid, axes proportional to lambda_i^(-1/2) (primary) and half that
  asphericity (bracket); exactly harmonic (most favourable). Clock map x = F(t) X, F'' = -Omega(t) F, F(t_i) = 1,
  F'(t_i) = H + D_shear, D_shear = -f H D(z_c) T_traceless (TTT shear on) or 0 (off). Mass inside r at t:
  rho_clock (4 pi / 3) prod_i min(r / s_i(t), R_L) (s_i singular values of F; within a factor 2). Fraction of clock mass
  passing within r_cap of the centre (the impact-parameter / angular-momentum criterion) by direct element sampling for
  the median shape. Rows: M_b 1e6, 1e8; z_c 10, 20; s 1, 0.1; nu 3 (2 and 4 on one row). Median, best 1 %, best of sample.
- T3 (`qsg3_grade.py`): seeds from V-action (and V-naive, reported); Eddington growth eps = 0.1, duty 1 and 0.5,
  t_Edd = sigma_T c / (4 pi G m_p); seeding at z_c plus the focus time; gate M(z 7.04) >= 10^6.9 / 10^7.3 / 10^7.7.

## 5. Kill tests (frozen) and labels

- K4 (graded first): per footing, V-action. SURVIVES if any system, profile, mu_K bracket and sampled shape (best of sample
  included; the exact sphere included) meets the HOLE criterion at N_S = 1 with M >= 1e4 Msun; otherwise FAILS. Also
  reported at N_S = 1e3 and as masses at 1 pc and 0.01 pc.
- K1 overproduction: on the systems where K4 survives (else on V-naive, reported): seed fraction f = M_seed / M_b; KILLS if
  f x 8.6e9 Msun > 1500 Msun (M33; section 6). NGC 205 and occupation reported.
- K2 abundance: comoving number density (Press-Schechter on the top-hat spectrum, sigma(M_b / f_b) at z_c) of fold holes
  reaching >= 10^6.9 Msun by z 7.04 at duty 1; KILLS (cannot supply QSO1-like / LRD holes) if < 1e-5 cMpc^-3. Above 1e-4 is
  reported, not a kill.
- K3 local mass density: rho_seed = f x rho_b x F_coll(> 1e5 / f_b at z 10) (Press-Schechter); KILLS if > 6.0e5 Msun/Mpc^3.
- Labels per footing (always NOT ADOPTED):
  - H-FOLD EXCLUDED: K4 FAILS; or K4 survives only where K1 or K3 kills.
  - H-FOLD ALLOWED ONLY IF <condition>: K4 survives only in a stated subset (mu_K bracket, profile, shape tail) where K1 and
    K3 pass; K2's word is attached.
  - H-FOLD CONSISTENT: K4 survives for the median shape at some recorded mu_K, and K1, K2, K3 pass.
  - NO VERDICT: a known answer the label rests on fails.
  Where the single-stream theory breaks down at the fold, the label concerns the most the fold could deliver (the ceiling
  holds at every moment the equations hold; the cap is a property of the law sector, not of single-streaming).

## 6. Literature inputs (PROVISIONAL; arXiv abstract pages read 2026-11-19)

- M33: M_BH < 1500 Msun (Gebhardt et al. 2001, astro-ph/0107135, abstract; confidence level not given there). Baryonic mass
  8.6e9 Msun = 0.02 x 4.3e11 (Corbelli et al. 2014, arXiv:1409.2665, abstract: halo mass and baryon fraction; product here).
- NGC 205: 6.8 (+95.6, -6.7) x 1e3 Msun at 3 sigma (Nguyen et al. 2019, arXiv:1901.05496, abstract). Reported.
- Occupation: > 20 % at 95 % for early types with log M* < 10 (Miller et al. 2015, arXiv:1403.4246, abstract). Reported.
- Local BH density: 4.6 (-1.4, +1.9) (h/0.7)^2 x 1e5 Msun/Mpc^3 (Marconi et al. 2004, astro-ph/0311619, abstract); K3 uses
  the upper end 6.5e5 (h/0.7)^2 = 6.0e5 at h 0.674.
- LRD density: the brief's bracket 1e-5 to 1e-4 cMpc^-3 at z 5-7 (sister lane QSG1 pins it); Greene et al. 2024
  (arXiv:2309.05714, abstract): about 1e-5 Mpc^-3 mag^-1 at z >~ 5.
- QSO1: z 7.04; masses as the brief (record L324); dynamical 5e7 Msun and "naked" (Juodzbalis et al., arXiv:2508.21748,
  via a search summary, not read in full); near-pristine gas (Maiolino et al., arXiv:2505.22567). Context only.

## 7. Known answers (`qsg3_ka.py`; a fail makes the rows resting on it NO VERDICT)

- KA1: COL1's setup (KD1 cosmology, Plummer eps 1 kpc, smoothstep ramp 1 Gyr from z 10, test shell at r0 = 0.01 kpc):
  focus times within 2e-4 Gyr of COL1's 0.1533 / 0.0824 / 0.0712 / 0.0633 Gyr, both footings.
- KA2: TTT spin of collisionless proto-haloes (nu 2, 3, 4; M_h 1e8, 1e10, 1e12; L = a^2 D' |eps I T| at turnaround,
  lambda = L |E|^(1/2) / (G M^(5/2)), E = -(3/5) G M^2 / R_ta): median lambda in [0.013, 0.12] ("of order 0.04"; TTT
  truncated at turnaround is known to run high by up to 2-3, FROM MEMORY).
- KA3: X14 shells with the exact U in a static uniform core, cold clock: max over time of the charge inside r <= (1 + 1e-3)
  a0 r^2 / G at the read radii, and >= 0.9 of it where the naive mass exceeds it.
- KA4: variational A^3 g(t_f) against direct shell integration (Plummer row): ratio within 5 % at A / r_b = 1e-2.
- KA5: the matrix model with a spherical core and no shear: all singular values vanish within 1e-6 of the spherical f = 0
  time.
- Reported only (comparators FROM MEMORY): sigma_8 near 0.81; BBKS most-probable e; the small-e tail exponent near 5.

## 8. MUTATE (separate output files)

- M1 (the brief's): an isotropic velocity dispersion sigma_v = 0.1 v_c(r_b) planted in V-naive, profile U, spherical: the
  naive K4 word on those rows must flip SURVIVES -> FAILS. If no such row reads SURVIVES, M1 cannot bite (disclosed).
- M2: V-action with the cap removed (U(y) -> y) and mu_K -> 0, profile U, spherical: the action's K4 word must flip
  FAILS -> SURVIVES (shows the word comes from the law sector).

## 9. Resources and files

nice -n 15, OMP_NUM_THREADS=1, RAM < 2 GB, minutes; nothing downloaded; relative paths only (REPO = parents[2]).
Scripts write *.out and *.json with their wall time. RESULT.md: verdict first, under ~100 lines, with the header line
"kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate."
