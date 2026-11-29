# GCR1 frozen criteria: the F3C gated collapse at the BBN line, spherical, both footings

kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. Untracked lane (commit freeze until Gaia
DR4); nothing committed. Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt,
never pooled. Written 2026-11-20 before any script of this lane exists and before any graded number. Owner's go: "Yes,
start it".

## 0. Inputs read (read only; nothing in them is edited)

SLR1 `REQUIREMENTS.md` (sealed sheet; walls W1-W3, rows H1-H14); SLR2a `RESULT.md`, `FROZEN_CRITERIA.md`, `AMENDMENT_A2/A3`,
`slr2a_k5.py` (gate, CP02 pointwise health test, Pi^6 blend), `slr2a_k1.py` (K1(a1), K1-M1), and the JSON windows of
F3C; AMW1 `RESULT.md`; COL1 `RESULT.md`, `col1_lib.py`, `col1_shell.py`, `col1_outer.py`, `col1_focus_check.py`; PIK1
`RESULT.md` (sections 1-4: Pi = div P = c^2 rho_halo; the key is invisible at linear order); QSG2 `RESULT.md`,
`qsg2_lib.py`, `qsg2_stageA.py`, `qsg2_stageBC.py`.

Record numbers seen before freezing (not this lane's): F3C windows at mu_B1b, reading J0: raw [-2.1, 0.4] / [-2.1, 0.6],
blend [-0.7, 0.4] / [-0.8, 0.6] (log10 xi, canonical / alt); m = mu Lstar = 193 / 204; band coercive while
R <= m / sqrt(max S'') (about 135); K1-M1 Q_ta/M_b = 1.7271 / 1.7273; COL1 first-event times (focus check) 0.0824 /
0.0712 Gyr at log M_b 10.45 / 10.7; AMT1 counts 9.51 / 29.50 / 59.49-59.50 at 10 / 30 / 60 r_M; AMW1 data-normalized
98.9 / 89.4 (all), 76.4 / 69.2 (late); QSG2: every seed channel met at the BBN line. A development speed check of a
numpy shell step (83 microseconds at 2000 shells; no physics number printed) was run in the scratchpad before this file.

**Hand reasoning before freezing (carries no weight until computed).** At mu = 8.89e6 per Mpc (1/mu = 0.11 pc), on
every resolved scale L the clock's charge N splits as dust N mu^2 S/(mu^2 S + k^2) and polarization Pi = N k^2/(mu^2 S + k^2);
so Pi ~ -lap N / mu^2 ~ N / (mu L)^2 and the stiffness force |A| ~ (K/mu^2)|grad N| are ~1e-8 of the dust and of gravity.
The gate (S'(0) = 0, S = 1 for Pi <= 0) then stays open on the resolved flow and the collapse is CDM-like. A fold caustic
puts structure below 1/mu, where Pi ~ N: u passes through the band in a layer whose R is the fold's Yukawa-smoothed
charge. I expect S1-0 and S2 to fail; these expectations are why those rows come first (kill-first), not a result.

## 1. Constants and settings (frozen)

- mu = mu_B1b per footing from KD1 (8.890114e6 / 8.889273e6 per Mpc). I0 from KD1; eps_bg = I0 / (2 mu^2);
  rho_d0 = I0 c^2 / (8 pi G) (SLR2a's threshold density). Lstar = 21.7 / 22.9 pc, m = mu Lstar. a0 from a0kit.
- Gate F3C: S(u) = exp(-max(u, 0)^3), u = Pi / (xi c^2 rho_d0) = rho_pol / (xi rho_d0). Health: CP02's pointwise
  test as coded in SLR2a (`healthy`, copied verbatim with its gate code); blend stiffness per SLR2a A3 (copied).
- Frozen thresholds (log10 xi; window lower edge, centre, upper edge): raw canonical {-2.1, -0.85, 0.4}, raw alt
  {-2.1, -0.75, 0.6}; blend canonical {-0.7, -0.15, 0.4}, blend alt {-0.8, -0.1, 0.6}. Raw is SLR2a's frozen screen,
  blend is the adopted action; both are reported, side by side.
- Cosmology of the graded runs: F1A `fit_B2_<footing>_cold.json` (h, omega_b, omega_c); Omega_r from KD1;
  Omega_Lambda = 1 - Omega_m - Omega_r. Record set-ups (KA1, KA3) use KD1's settings, as those lanes did.
- Units kpc, km/s, Msun (COL1's); G = 4.30091e-6.

## 2. The run (frozen)

- **Seed and start.** Point baryon mass M_b, log M_b in {9.5, 10.0, 10.5, 11.0}, switched on at once at z_i in {10, 30}
  (the generous start; K1 shows a 1 Gyr ramp delivers less), Plummer softening eps = 1 kpc (COL1). Every shell starts in
  Hubble flow, r = a_i X, v = H(a_i) r (COL1 / K1).
- **Shells.** N = 2000, comoving Lagrangian X log-spaced from X_min = 0.18 Mpc (M_b / 1e11)^(1/3) to X_max = 8 Mpc
  (M_b / 1e11)^(1/3). The matter inside X_min (about 1 % of M_b) is a central point mass from the start. Each shell
  carries matter (Omega_m: the clock's cold charge plus diffuse baryons, which cluster with it: K1-M1's convention); the
  cold share is f_d = Omega_d / Omega_m.
- **Forces.** Point mass (M_b + core) with Plummer eps; shells' self-gravity by sorted enclosed mass with half the own
  shell, Plummer eps_s = 0.3 kpc; Lambda (+Omega_L H0^2 r) and homogeneous radiation (-Omega_r H0^2 a^-4 r).
- **Gate on, self-gravity on, law sector on, multi-stream completion K1(a1).** Shells pass through each other and through
  the centre (reflection); each shell is one stream obeying action (A)'s flow; one shared field: the summed charge
  sources gravity and one h (one polarization field). In the dust branch h = K n / (mu^2 S), A = -grad h, K P = U(A),
  Pi = div P. The stiffness / law force A and the gate's deviation 1 - S are computed on the coarse flow at every
  snapshot and dropped from the integrator; this reduction is allowed only if max |A|/g <= 1e-6 and max u^3 <= 1e-6 on
  [3 eps, 60 r_M] in that run (KA6), else the run is NO VERDICT (numerical limit). The gate does not enter the dynamics
  otherwise, so one run serves every xi.
- **Integrator.** KDK leapfrog, global step dt = 0.05 min_i min(r_eff/|v|, sqrt(r_eff/|a|)), r_eff = sqrt(r^2 + eps^2),
  dt <= 1 Myr, to a = 1. Snapshots every 0.5 Gyr from the start and at z = 6, 3, 2, 1, 0.5, 0. Fold checks every 25
  steps until the first fold outside 3 eps, then at every snapshot.
- **Coarse flow.** Cold density binned in ln r (width 0.05) from eps to 4 x 60 r_M, smoothed by a Gaussian in ln r of
  width sigma; graded sigma = 0.05 (the most favourable to the gate shutting), 0.1 and 0.2 reported.
  U(r) = -lap(n_s) / (mu^2 rho_d0) (positive part); u = U / xi. |A|/g = (K/mu^2) |dn_s/dr| / g.
- **Folds.** Local extrema of r(X) at fixed time (Lagrangian neighbours), parabola through three shells, at r_c > 3 eps.
  Per-fold density n = C d^(-1/2), C = 2 rho_d X_c^2 / (r_c^2 sqrt(2 |r''_XX|)) (two streams); the fold's own
  Yukawa-smoothed charge at the fold (mu/2) Int e^(-mu s) C s^(-1/2) ds = (sqrt(pi)/2) C sqrt(mu) gives
  R_min = (sqrt(pi)/2) C sqrt(mu) / (xi rho_d0) (other streams omitted: biased toward health).
  The polarization charge of a fold layer is 4 pi r_c^2 c_pol C mu^(-1/2), c_pol computed once (KA5).

## 3. Stages, in kill-first order (rows in order; within a stage, rows after a kill are not graded)

**S1 junction (BCS1 O2).**
- S1-0 held interior. FAIL at xi if u = U/xi < 0.874 at every r in [r_M, 60 r_M] at every snapshot (the dust branch never
  loses self-consistency on resolved scales, so the gate cannot start to shut and no held interior can form); PASS if at
  z = 0 u >= 3 on all of [r_M, 10 r_M]; otherwise NO VERDICT (needs the nonlinear gated h solve). Reported: max |A|/g
  (a held clock has |A|/g ~ 1).
- S1-1 exterior free-falling (J0): |A|/g <= 0.01 in [60, 66] r_M at z = 0.
- S1-2 offset where u crosses the band: CP02 test passes over u in [0.3, 30] at R_J = (1 + delta_ext)/xi,
  eps = R_J xi eps_bg (the dust-branch offset; this is SLR2a's |h - h_bg|/c^2 <= 3.4e-20 xi in exact form).
- S1-3 dust overdensity just outside: delta_ext <= 135 xi - 1, delta_ext = mean cold density in [60, 66] r_M at z = 0
  over rho_d0, minus 1.

**S2 band entry.**
- S2-1 the first fold outside 3 eps: at the first fold check where one exists, the fold with the smallest R_min; FAIL at
  xi if the CP02 test fails anywhere in u in [0.3, 30] at R = R_min (raw m, or blend m and gamma Pi per A3).
- S2-2 every fold at every check to z = 0 (the smallest R_min of the run).
- S2-3 the coarse flow: wherever u >= 0.874 on [3 eps, 60 r_M], the CP02 test at R = n_s/(xi rho_d0).
- Reported: the first passage through the centre (COL1's event): time and R >= f_d m_shell / ((4 pi/3) mu^-3 xi rho_d0).

**S3 delivery** (z = 0; Y = M_cold(< k r_M,obs) / M_b,obs, k = 10, 30, 60).
- Baryon brackets: L0 none (M_b,obs = M_b); L1 F_b = 0.091 removed after collapse (M_b,obs = 0.091 M_seed,
  r_M,obs from M_b,obs; the cold profile is held at its z = 0 form, an upper bound on Y); L2 never accreted (seed =
  M_b,obs throughout; equal to L0 by construction, stated). L1 at observed log M_b 9.5-11 uses the scale-free map
  M_cold(< r; M_s) = (M_s/M_1) M_cold(< r (M_1/M_s)^(1/3); M_1) from the nearest run (valid where the mapped radius is
  >= 3 eps; KA7).
- S3-1 amount: PASS on a footing iff for every observed mass, the maximum over z_i and L0 / L1 / L2 of Y_60 >= 59.49 /
  59.50 (AMT1). Reported: Y_10, Y_30 against 9.51 / 29.50; Y_60 against 98.9 / 89.4 and 76.4 / 69.2 (AMW1); the
  gated / ungated ratio bound from KA6.
- S3-2 extra dust vs KiDS host-free (H9 proxy, SLR2a W1): the cold charge not in a held region,
  M_x(< r) = M_cold(< r) - rho_d (4 pi/3) r^3, from 3 kpc, must be <= (mu_lim^2/G) Int_3kpc^r dPhi_J r'^2 dr' for r up
  to min(1 Mpc, 60 r_M), log M_b 10, 10.5, 11, mu_lim 1.00 / 0.765 per Mpc, dPhi_J from the law's point-mass potential
  zero at 60 r_M (SLR2a). Reported always: the share of M_cold(< 60 r_M) in the law's standing state (held regions plus
  fold-layer polarization) vs extra dust; the dust-only lensing M_cold / M_ph,law at 100 and 300 kpc against
  1.270 +- 0.207 / 1.161 +- 0.189 (H9's late types).

**S4 seeds and SPARC.**
- S4-1 (H4): QSG2's channels with gated dust at mu = mu_B1b (exact, not the grid's 1e7): the gate is invisible at linear
  order (S'(0) = 0; PIK1 theorem), so the cut spectra are QSG2's POLY and TPA1 at mu_B1b, computed now with QSG2's
  library (read only, no bytecode written there). PASS iff every channel (LIGHT, HEAVY-4, HEAVY-5) is MET at D = 1,
  target 7.3, both n_LRD, sharp-k, in both brackets. Reported: the seed halos' coarse gate at z_first,
  u ~ 18 pi^2 (1+z)^3 / ((mu r_vir)^2 xi) for a cored halo, and the CP02 test at R = 18 pi^2 (1+z)^3 / xi.
- S4-2 (H8): f = M_cold(< r) / M_b at r = 2, 3, 4 R_d (R_d = 10^(-3.31 + 0.35 log M_b) kpc, COL1 Part 0), floored at
  3 eps, L0; FAIL iff for every z_i some mass has f > 0.33 / 0.19.

**Labels.** Per footing and per stiffness bracket, per frozen xi and z_i: the outcome is FAILS AT the first stage with a
failed row (a FAIL anywhere kills that xi), else NO VERDICT (first stage that could not be decided), else PASSES.
The xi outcome is the best over z_i; the footing label is the best xi outcome (PASSES > NO VERDICT > FAILS, a later
failing stage ranking above an earlier one). Words: `F3C GATED COLLAPSE PASSES S1-S4` / `FAILS AT <stage, row>` /
`NO VERDICT (<missing equation or numerical limit>)`. Always NOT ADOPTED. Every stage is computed and reported.

## 4. Known answers (each must pass, else the part resting on it reads NO VERDICT)

- KA1 (gate off, S = 1, reproduces SLR2a K1(a1)'s self-gravity number): K1-M1's set-up (KD1 cosmology, z_i 10, linear
  ramp over 1 Gyr from the start, M_b 1e11, whole-matter self-gravity, Lambda and radiation): Q_ta/M_b = 1.7271 / 1.7273
  within 1 %.
- KA2 (law off and gate off: CDM-like secondary infall): EdS (Omega_m = 1, h 0.674), point seed 1e11 at a_i = 0.01, eps
  5 kpc: at a = 1 the mean density inside r_ta is (3 pi/4)^2 = 5.55 x mean within 3 %; the log slope of the binned
  multi-stream density on [0.05, 0.3] r_ta is -2.25 +- 0.15 (Bertschinger 1985; Fillmore & Goldreich 1984, point seed:
  9/4; FROM MEMORY).
- KA3 (COL1's fold time in COL1's set-up): KD1 cosmology, z_i 10, smoothstep ramp over 1 Gyr, eps 1 kpc, test shells on
  the uniform background, Lambda: first shell crossing at 0.0824 / 0.0712 Gyr after the start (log M_b 10.45 / 10.7,
  canonical) within 5e-3 relative.
- KA4: M_b = 0, z_i 30, self-gravity on, X from 200 kpc: |r/(a X) - 1| <= 3e-3 for every shell at a = 1.
- KA5: CP02's two constrained examples through the copied health code (SLR2a KA5 values, 1e-4); gate code vs sympy
  (1e-10); the Yukawa fold integral equals (sqrt(pi)/2) sqrt(mu) within 1e-3 numerically.
- KA6: in every graded run, max |A|/g <= 1e-6 and max u^3 <= 1e-6 on the coarse flow over [3 eps, 60 r_M] at the
  smallest frozen xi wherever u > 0 (the dust-branch reduction).
- KA7: scale freedom: M_cold(< s M^(1/3)) / M of the four masses agree within 2 % at scaled radii where all are >= 3 eps
  and <= 60 r_M of the smallest mass (per footing, per z_i). Needed for L1; if it fails, L1 reads NO VERDICT.

## 5. MUTATE (separate `*_MUTATE` outputs; each must bite)

- M1 planted held interior (J0): at z = 0 the SLR2a static state is imposed inside 60 r_M (u = rho_halo/(xi rho_d0)) and
  the collapse's exterior kept: S1-0 must flip to PASS on both footings.
- M2 = M1 with the exterior held (I0): offset at the junction eps_bg + G M_tot/(r_J c^2), M_tot = M_b (sqrt(3600.25) +
  0.5): S1-2 must FAIL at every xi.
- M3 stiffness gamma_L x 1e40: S2-1 must flip to PASS on both footings.
- M4 dynamics, self-gravity off (test shells on the uniform background), canonical log M_b 10.5, z_i 10: Y_60 (L0) must
  fall by at least x1.5 against the primary run.

## 6. Limits stated now

Spherical; radial orbits (no angular momentum, so shells pass through the centre); point seed in Hubble flow, no
primordial region perturbation (AMW1's F_c = 1 route stays its arithmetic, not modelled); diffuse baryons collisionless
in the shells; softening eps / eps_s; no hierarchical substructure (the minihalo route is reported in S4-1); CP02's
coefficients applied pointwise (SLR2a's disclosed extension); fold layers locally planar. Compute: nice 15, one thread,
RAM < 2 GB, outputs summaries only (< 150 MB), total under ~45 minutes. No Lean (not a deposit). Relative paths only.
