# PAL1 FROZEN CRITERIA: Pal 4 and Pal 14 under form B, with orbits, tides and motion (NGC 2419 as a control)

2026-12-07. Written and committed alone, before any script output, prediction, likelihood or word of this lane
exists. CLX1 ledger entry N7 (`closure_2026_12_07/CLX1_closure_ledger/README.md`, list (ii) item 7; `STEP_MAP.md`
step 30 and row 7 of section 3). Adopts nothing: form B (RTS1), rule 6 and P9 stay ADOPTED. kappa = 1/2 and 5.41 are
FITTED. Footings never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Cold dark energy is a gravitating
field component, never a particle.

## 1. Question

Does form B (the law g^2/(a0 + g) = g_N, i.e. nu(y) = 1/2 + sqrt(1/4 + 1/y); the L* = 25 pc grad-div screen of RTS1,
gamma_L = K L*^2/2; the Milky Way's external field read by the owner's 2026-11-12 actual-field convention) predict the
measured line-of-sight velocity dispersions of the remote outer-halo globular clusters Pal 4 and Pal 14, whose sizes
sit near or above L* and whose internal fields are below a0? NGC 2419 is graded as a CONTROL (STEP_MAP: "NGC 2419 as a
control"), never as a primary row. GR predicts Newtonian dynamics on the stars (no halo), here called NEWTON.

## 2. What the record already holds (read before this file; nothing is redone blind)

- **D10** (`doors_push_2026_10_22/D10_native_Lstar/`): form B's static field equation (the C4-literal stiffened sector,
  gamma_F = 0, grad-div stiffness L*^2/2 = form B's gamma_L / K) solved in the Galaxy's field for Plummer clusters.
  It fitted L* from these clusters: floor L*_95 21.68 / 22.85 pc. So G6 "PASSES by construction" (RTS1 table; STEP_MAP
  step 30: "OVERSTATED ... No lane treats Pal 4 and Pal 14 as moving or tidal"). D10 printed, at Ups_V 1.67, E_mid,
  canonical, sigma_p AQUAL / L* 24 pc / Newton: Pal 4 2.16 / 1.28 / 0.97 (obs 0.88); Pal 14 1.41 / 0.90 / 0.56
  (obs 0.71); NGC 2419 5.81 / 5.54 / 4.36 (obs 4.77). D10 did not model tides, orbits or mass segregation.
- **MVS1** (`closure_2026_12_04/MVS1_moving_sources_at_p9/`, e6e9c4d0ea): a cluster moving through the Milky Way's
  clock at 50-300 km/s is hypersonic (Mach >= 81.7) and its law boost is not carried: sigma excess over Newton
  <= 4.4e-4 (number only; G6 still PASSES).
- **ARA6** (closure_2026_12_03): D10's solver is form B's globular row; the chain xi is a different law.
- **GFC2** (closure_2026_12_04): 22 inner clusters, UNDECIDED / UNDECIDED; these three clusters not in it.
- **hunt_2026 h93**, **CFG332**, **CFG334**, **CFG820**, **E4**: standard-MOND-machinery and Wolf-estimator precursors;
  CFG332 supplies L_V, r_h,l, the MF-slope M/L branches; CFG334 the binary generator. STANDING "coherence-length law"
  (f27 / f29): "Three of four outer-halo globular clusters want xi ~ 50-140 pc (Pal 3 discordant)" (a different,
  smoothing law; information only).
- **External-field convention** (OWNER 2026-11-12, `campaign_fresh_gravity/OWNER_DECISION_2026-11-12_EXTERNAL_FIELD_READING.md`):
  the Milky Way's own environment enters its kernel as e_N = 0.000160 (canonical) / 0.000110 (alt).

## 3. Readings of form B (each graded alone; never combined)

- **R-S (static):** D10's solver, unmodified (`d10_solver.py` imported from D10's folder), at L* = 25 pc exactly. The
  cluster sits at rest in a uniform external field x_e = g_MW(R_GC) / a0.
- **R-M (moving, MVS1):** the cluster moves hypersonically through the Milky Way's clock; the law boost is not carried.
  Predicted sigma = Newton x (1 + 4.4e-4) (MVS1's bound, applied in full).
- **NEWTON** (GR on the stars): Plummer Jeans with g_N, same mass and tracer model.
- Information only (no word): AQUAL (L* = 0, the bare law with the external field) and L* = 20 / 30 pc.

## 4. Inputs (all public; ledger in `PAL1_INPUTS.md`, committed with this file)

- **Photometry and structure:** CFG332's L_V and r_h,l (as D10); Baumgardt catalogue distances (on disk).
- **Primary dispersions (D-B):** the Baumgardt online profile table on disk (`real_research/data/globular_clusters/
  baumgardt_gc_veldisp_profiles.tsv`): Pal 4 0.88 +0.20/-0.17 (N 23) at 26.71"; Pal 14 0.71 +0.18/-0.14 (N 16) at
  77.12"; NGC 2419 at r_h,l as CFG332 interpolated it (4.77 +- 0.48, N 62). Symmetrised error as CFG332 / D10.
- **Data control (D-P):** each cluster's original paper value as recorded in `PAL1_INPUTS.md` section B (Frank et al.
  2012 for Pal 4; Jordi et al. 2009 for Pal 14; Ibata et al. 2011 for NGC 2419), radius and N as published.
- **Orbits:** Baumgardt catalogue orbit table (`data/baumgardt_orbits_table.txt`, fetched 2026-12-07 from the public
  page people.smp.uq.edu.au/HolgerBaumgardt/globular/orbits_table.txt, sha256 c95a0855...bda3): RA, Dec, distance,
  RV, Gaia EDR3 proper motions (Vasiliev & Baumgardt 2021) with errors and correlation. The orbits are integrated HERE
  in the law field of the Milky Way's baryons (record-native), not taken from the catalogue's Newtonian-halo R_peri.
- **Milky Way field (x_e and orbits):** baryons as a Hernquist sphere, a_H = 3 kpc (A60 / D10), field from the law with
  the actual-field e_N (UDP1 / FRD1 `g_law`, copied). Mass bracket as D10: E_mid 6.0e10 Msun (central), E_lo 4.0e10,
  E_hi D10's kinematic value per footing. Solar frame: astropy Galactocentric defaults (v4.0).

## 5. Model of each cluster

- Mass Plummer with scale a_m = s x r_h,l; tracer (giants) Plummer with scale r_h,l. Central s = 1 (mass = light, as
  D10); control s = 1.3 (mass segregation: the mass more extended than the giants).
- M = Ups_V L_V. Ups_V priors: **P1 (central)** log-normal centre 1.6, width 0.15 dex (CFG332 SPS, as D10);
  controls **P2 / P3** CFG332 MF-slope branches K / S (as D10); **P0** the published star-count mass, where one exists
  (`PAL1_INPUTS.md` section C), as a log-normal in M with its published error (floor 0.05 dex).
- Isotropic spherical Jeans on the solid-angle monopole of the radial field (D10's E-P), projected at the RV radius.
- Binaries as CFG334 / D10: single epoch, f_b 0.3 central (controls 0 and 0.5), DM91 periods; per-cluster error e_c
  calibrated so the f_b = 0 spread of ln sigma-hat equals eso / so; likelihood = KDE of simulated ln sigma-hat at the
  observed ln sigma (fixed seeds).
- **Tidal heating (control with a frozen range):** the equilibrium dispersion is sigma_eq^2 = (1 - h) sigma_obs^2,
  h = 0 central, h = 0.2 control (up to 20 % of sigma^2 from non-equilibrium heating or escapers). Applied by scaling
  the observed sigma and its error by sqrt(1 - h).

## 6. Statistics

For each cluster c, footing f, reading X and cell (data, prior, f_b, MW bracket, s, h):
chi2_X = -2 ln Integral prior(Ups) p(ln sigma_obs | sigma_X(Ups)) dUps (D10's construction; Ups grid 0.1-8, 15 log
points, 600-point interpolation). Delta = chi2_R - chi2_NEWTON. Predictive p-value p_X = 2 min(F, 1 - F), F the
fraction of the prior-marginal predictive distribution of sigma-hat (binaries and errors included) at or below
sigma_obs (equal-tailed; Monte Carlo, 20,000 draws, fixed seed).

## 7. Equilibrium lines (frozen; evaluated on the law orbit, E_mid, per footing)

Orbit: 400 Monte Carlo draws over distance, RV and both proper motions (with their correlation), integrated backwards
3 Gyr (leapfrog, dt 0.2 Myr) in the law field. Last pericentre R_p, the speed there V_p, and the time since it t_p.
Cluster mass for tides: Newtonian, Ups 1.6 (the smallest Jacobi radius any reading allows).
- **E1 (bound at the RV radius at pericentre):** r_J(R_p) >= 2 R_bin, with r_J = (G M / (Omega^2 - dg/dR))^(1/3),
  Omega^2 = g/R, the law field g(R).
- **E2 (re-virialised since that pericentre):** t_p >= 5 t_cross, t_cross = R_bin / sigma_obs. If no pericentre in
  3 Gyr, E2 passes.
- **E3 (inside its tidal radius now):** r_J(R_GC now) >= 3 R_bin.
A line holds if it holds at the central draw (the catalogue's central distance, RV and proper motions); the fraction
of the 400 draws failing it is reported. If any line fails, the
cluster's word is **NOT EVALUABLE (TIDES)** on that footing, whatever the likelihoods say (they are still printed).

## 8. Words (per cluster, per footing, per reading R-S and R-M; never pooled)

At the central cell (D-B, P1, f_b 0.3, E_mid, s = 1, h = 0), in this order:
1. Any equilibrium line fails -> **NOT EVALUABLE (TIDES)**.
2. Delta >= +3.84 -> **NEWTON PREFERRED**.
3. Delta <= -3.84 -> **FORM B PREFERRED**.
4. |Delta| < 3.84 and p_R >= 0.05 -> **FORM B CONSISTENT**.
5. |Delta| < 3.84 and p_R < 0.05 -> **NOT EVALUABLE (NEITHER DESCRIBES THE DATA)**.
Qualifiers (the word stands, the qualifier is printed beside it):
- **NO POWER** when the reading's predicted median sigma differs from Newton's by less than the observed error
  (always true for R-M; then FORM B CONSISTENT means only "Newton fits").
- **FRAGILE (cells ...)** when any single control (P0, P2, P3; f_b 0 / 0.5; E_lo / E_hi; s 1.3; h 0.2) changes the
  word; **DEPENDS ON THE DISPERSION ADOPTED** when D-P changes it.
NGC 2419's word is printed under CONTROL and enters no summary.

## 9. By-hand expectations (before any number; from D10's printed values and the error sizes)

- R-S, Pal 4: sigma_B / sigma_obs about 1.45 at Ups 1.6 against a combined log error near 0.25 -> chi2 about 2;
  Newton about 0.2. Delta about +2: **FORM B CONSISTENT**, p near 0.1, FRAGILE under P0/P1 changes likely.
- R-S, Pal 14 (D-B 0.71): form B 0.90 and Newton 0.56 bracket the observation: Delta near 0, **FORM B CONSISTENT**.
  With Jordi's 0.38 +- 0.12 (D-P) Delta near +5: **NEWTON PREFERRED**, so DEPENDS ON THE DISPERSION ADOPTED expected.
- Pal 14's catalogue pericentre is small (3.75 kpc in a Newtonian halo potential): a Jacobi radius near 25 pc there
  against r_h,l 27.6 pc. E1 may fail: NOT EVALUABLE (TIDES) is a live outcome for Pal 14. The law orbit (baryons only)
  may move the pericentre outward.
- R-M: NO POWER on every cluster; FORM B CONSISTENT wherever Newton fits.
- NGC 2419 (control): Delta below 2 in R-S; FORM B CONSISTENT.

## 10. Controls and checks (script prints `Kn PASS/FAIL`; exit 0 iff all pass)

- **K0** the law: this script's nu equals the record's grader (UDP1 `nu`) at 20 points to 1e-12.
- **K1** D10 reproduced: R-S machinery on D10's own Ups and L* grids (log-interpolated to 24 pc as D10 printed it),
  Ups 1.67 grid point, E_mid, s = 1, gives D10's printed sigma_p within 0.003 km/s: canonical Pal 4 1.280, Pal 14
  0.900, NGC 2419 5.543; alt 1.286, 0.912, 5.638.
- **K2** Newton limit: the solver at Lambda = 1e4 equals the analytic Newtonian Jeans to 2e-3.
- **K3** segregated Jeans at s = 1 equals D10's `jeans` to 1e-6; at s = 1.3 the Newtonian luminosity-weighted sigma^2
  equals the tracer virial integral to 2e-3.
- **K4** orbits: astropy R_GC equals the catalogue R_GC to 3 %; a Kepler test orbit returns its analytic pericentre to
  1e-3 and conserves energy to 1e-6.
- **K5** binaries: CFG334's primary reproduced (D10 K8 lines).
- **K6** p-value calibration: for a planted observation drawn from the predictive distribution, p is uniform (KS
  p > 0.01 over 500 plants).
- **K7** planted answers: a plant at Newton's sigma (Pal 4 setup) reads NEWTON-side (Delta > 0); a plant at R-S's
  sigma reads form-B-side (Delta < 0).
- **MUTATE** (`--mutate`): the form B static column uses L* = 0 (screen off). It must flip at least one primary word
  (by D10, Pal 4 under AQUAL is far from the data) and K1 must fail; the run exits 1.
- **Lean:** `PAL1.lean` re-derives every printed word by `decide` from integer Delta x 100, p x 1000 and the
  equilibrium flags; `PAL1_MUTATE.lean` claims a wrong word and must exit != 0.

## 11. Outputs

`pal1.py` -> `pal1.out`, `pal1.json`; `pal1_MUTATE.out` / `.json`; `PAL1.lean`, `PAL1_MUTATE.lean` and their outputs;
`RESULT.md`. Single thread, nice 15, < 1 GB RSS. Nothing in project_apeiron. No ΛCDM input enters any prediction.
