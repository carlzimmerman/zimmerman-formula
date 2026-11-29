# SLR2b RESULT: key-level second-law keys K2, K3, K4 screened against the SLR1 sheet; K6 read from the record

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Screen, not a construction.

Criteria `FROZEN_CRITERIA.md` sha256 eda1a6cb... sealed 2026-11-20T12:40:47Z (`SEAL.md`), before any script. `AMENDMENT_A1.md`
(implementation, before any number: the K2-T bound uses FLD1's z_i 30 run). SLR1 sheet hash checked: match. Untracked;
nothing committed. Footings canonical / alt, never pooled. All KAs pass; all four MUTATE twins bite; the rerun is identical
apart from timing lines.

## Verdict (canonical / alt)

| key | label | what decides it | T rows (never pass / fail) |
|---|---|---|---|
| K2-T, proper time since the gas first converged, threshold Delta t* | **PARTIAL (W1 ONLY); H7, H8 (RC100), H9 NOT DECIDED** / same | W2 unanswered. At the upper bound R_set <= R_ta(t - Delta t*) only the Delta t* = 2.25 Gyr cell passes all three edges: f_ub 1.77 at z 0.3 (KiDS needs >= 1.004 / 1.050), 0.48 at z 2.29 (RC100 needs >= 0.391), max 0.59 at z 2.2-2.8 (forest needs <= 0.722 / 0.725). 2.0 Gyr fails the forest (0.855); 2.5 Gyr fails RC100 (0.214) | T6 maybe (recent outskirts stay cold); T3, T5 sign not set; T1, T2, T4, T7 not moved |
| K2-N, orbits since that moment | **FAILS AT H7 / H9** / same | self-similar: R_ta / R_fold is 2.04 at z 0.3 and up to 2.41 at z 2.2-2.8, so f(0.3) / f(forest) = 0.847 / 0.847 against the 1.391 / 1.448 needed | none |
| K3, delta_b = rho_b / mean rho_b(z) | **FAILS AT H7 / H9** / same | in the record's halo model the delta_b surface tracks R_fold: f = 0.79-0.92 over z 0-2.8. The best threshold (delta_th 447 / 422) leaves KiDS at 0.848 / 0.868 and the forest at 0.850 / 0.873. Margin 0.845 / 0.827; no threshold in 241 passes | none |
| K4, rho_b | **FAILS AT H6** / same | in FRW the KiDS soft region's densities are the cosmic mean at z 3.1-8.0 (most lenient bracket), so F <= 1.00 / 0.765 per Mpc there. T^2(k 1 h/Mpc, z 0) = 0.530 / 0.513 against 0.835 | none |
| K6 | **CLS2 is right; DOORS.md lines 326-328 are wrong** | see the K6 section | |

## The three walls (all candidates)
- **W1, constant:** met by construction for K2 (sigma = 0 everywhere before any latch, so F(0) >= 8.89e6; sigma > Delta t*
  in old hosts, so F_soft sits in MK1's shared window 0.912-1.00 / 0.759-0.765). Met statically for K3 (delta_b = 1 early,
  >= 32 in every KiDS soft region) and K4 (244 Msun/pc^3 at z 3400 against <= 1.8e-4 in halos). K4's background track
  is booked under H5 / H6, not W1.
- **W2, amount: unanswered by all three.** A coefficient F changes how cold the charge is and where it stands. It does not
  change the 5.41 per baryon in a host's Lagrangian region or the 1.06 the flow delivers. The only arithmetic route to
  59.5 is segregation, F_b / F_c = 0.0909, which GAS1 excludes.
- **W3, compactness: untouched.** The barrier sits in W, not in K. No candidate makes a compact object from the
  polarization charge; seeds stay with the cold dust (H4).
- **Section 4:** none uses a closed key. K2 reads the baryon theta_b only through a latch, not the clock's theta. K3 uses
  explicit tau; its tau-free form G rho_b / theta^2 is a theta key (TK1, Theorem G) and is not screened. K4 is a stiffness
  coupling; R541A's (i-b) term -alpha rho_b (Q - 1)^2 is its linear case with the sign that lowers the coefficient (a
  ghost); K4 needs the other sign. R541A-E themselves are share-fixing couplings.

## K4 in detail (decisive: the background track)
- KiDS soft region (30 kpc to 1.004 / 1.050 R_fold(0.3) = 144-183 kpc) in four brackets, and the FRW epoch with the same
  mean baryon density: HGE1 gas 2.3e10 -> z 3.2-8.0; 1.0e11 -> z 5.9-13.6; 1.8e11 -> z 7.4-16.8; halo model -> z 7.6-29.9
  (alt within 0.15).
- Growth (QSG2's TPA1 equations, no gas pressure, F = F_soft inside the window, infinity outside, which is the most
  generous choice). Per bracket, canonical: H5 (mean (D/D_ref)^2, k 0.05 h/Mpc) 0.976 / 0.935 / 0.908 / 0.753; H6 0.530 /
  0.508 / 0.504 / 0.303; forest scale k 15 at z 2.5: 0.619 / 0.531 / 0.517 / 0.312. Alt: H5 0.960 / 0.898 / 0.861 / 0.668;
  H6 0.513 / 0.495 / 0.492 / 0.291.
- Read on its most lenient bracket, H5 passes at k 0.05 (0.976 / 0.960 against 0.928) but fails at k 0.1 (0.918 / 0.877).
  H6 fails in every bracket. SV5's T0.2 tolerates lambda_s >= 3 Mpc only below z 0.25; here lambda_J = 6.3 / 8.2 Mpc from
  z 3.1.
- Same-density conflicts (regime table, reported only; FROM MEMORY inputs marked there): forest absorbers at delta 10,
  z 2.5 (2.7e-6 Msun/pc^3) sit inside the KiDS band; SPARC's mean density inside R_last (median 6.8e-4, N 175) is the
  background at z 47, the seed epoch (F <= 7.08 against >= 5.6e3); Saturn's orbit is the background at z 63.

## K3 and K2-N in detail (decisive: the settled-radius pair of SRH1)
- SRH1 showed that a constant f cannot satisfy both the forest (f <= 0.722 at z 2.2-2.8) and KiDS (f >= 1.004 at z 0.3).
  Only a tilt toward larger f late opens a window (A1 post hoc, beta -1 to -0.5). KA2 reproduces both statements.
- A key that is self-similar gives f about constant. A delta_b threshold and an orbit count are both self-similar.
  - K3's f(z) at log M_b 10: 0.917 / 0.854 / 0.785 / 0.805 / 0.823 / 0.850 at z 0 / 0.3 / 1 / 2.2 / 2.5 / 2.8.
  - K2-N's ratio tilts the wrong way (0.85 against >= 1.39). The Lambda era slows an orbit clock late (rate x0.882 at
    z 0.3), which makes it worse.
  - Sensitivity to FLD1's start redshift (z_i 10 / 20 / 30): 0.850 / 0.877 / 0.890. The strict forest set gives
    0.822 / 0.806 (K2-N / K3).
- K3 extras: X22's threshold window 100-3.4e4 contains the best delta_th (about 450), but the pair fails anyway. The shift
  charge sourced by explicit tau is <= 8.7e-5 per Hubble time for a 7-dex step over a factor 3 in delta_b: negligible.
  The baryon-fluid compressibility at a steep F is flagged, not graded.

## K2-T: what it is and the next construction step
- **Form:** sigma advected with the gas, `u_b . d sigma = ell`, latch `u_b . d ell = Gam Theta(-theta_b)(1 - ell)`, both by
  multipliers; mu_K -> F(sigma). sigma = 0 in FRW, the linear web and young seeds, so H1-H4, H13, the linear H5 / H6 and
  QSG2's nonlinear line are met by construction; old discs, groups, clusters and the Solar System are soft. Cost: one new
  constant, Delta t* about 2.25 Gyr, FITTED if used, like kappa.
- **Not decided because** the bound passes in one 0.25 Gyr cell only, and the shell bounding R_set at z 2.29 turned around
  near z 8.5 and has fallen for 2.25 Gyr, so its true radius is well inside the bound. RC100 needs at least 0.81 of the
  bound: H8 (RC100) is the likely failure, not computed. Health (H12): inert around FRW (theta_b = 3H > 0), matter second
  order on shell; the theta_b step makes the action non-smooth and the multipliers push on the gas by about
  (rho_K / rho_b) |Phi| / 2 per unit mass. Flagged, not graded.
- **Exact next step:** (1) replace the bound by the true radius of the shell that turned around at t - Delta t*, from FLD1's
  shell trajectories (z_i 30 runs, every mass SRH1 uses); (2) freeze, then run SRH1's G1 (srh1_hm), G2, G3 and G4
  (srh1_lens) on Delta t* 2.0-2.5 Gyr in steps of 0.05; (3) write the latch's coupled equations with the gas and check
  well-posedness beyond FRW. Even a pass leaves PARTIAL (W1 ONLY): nothing here answers W2.

## K6: per-galaxy halos inside clusters
- `hy4_preview_push/EXITS.md:135` (commit c5d897706f, 11-11 23:00) names exit 7 and assigns it to HY4-10 CLS2.
- CLS2 froze it as candidate (d), "a superposition of galaxy halos, one per member" (`FROZEN_CRITERIA.md:130`, kills
  K-D1 to K-D3 at :173-175; 7630e48454, 21:30). It graded it in `RESULT.md:100-147` (f0cf881ffd, 21:45): KILLED BY PROOF.
  K-D1 and K-D3 fire; K-D2 does not.
  - The EFE-truncated sum is +0.507 / +0.475 dex, worse than the law; with only the stars truncated it equals the cluster
    law to 0.005 / 0.006 dex.
  - The untruncated sum is the law with a0 -> N_eff a0. It needs N_eff 58 / 44 with a 2.0-3.6 x radial spread, and a real
    member mass function overshoots by 0.23-0.27 dex.
- `DOORS.md:326-328` (0e2b0a5489, 11-12 00:53, three hours after CLS2's result) says "which CLS2 did not try". That is
  wrong on the record, and DOORS's own preface says "Where this file and a lane's own RESULT.md differ, the lane is right."
- No new grading. A lane reopening K6 would need a term outside action (A) that lets each member keep its own charge in
  the cluster's field, since K-D3 says the static spherical law sees only enclosed baryons. XF1 found the host's sweep
  removes a moving body's own phantom. Such a term is a per-member clock (K2-like) and must also answer W2.

## Checks, twins, compute, files
- KA1-KA7 pass: R_fold reproduces SRH1's KA-F to 0.01 kpc; the growth ODE gives exactly 1 with an empty window, EdS slope 1
  to 6e-15 and the soft-everywhere exponent 0.6095 (analytic 0.6095); halo-model and beta-model integrals match closed forms.
- Twins: M1 (R_fold at 3.1 - z) K2-N ratio 0.847 -> 5.37 and K3's window opens; M2 (F_soft x 1e7) K4's ratios -> 1.0000;
  M3 (c frozen at z 0) K3 margin 0.845 -> 0.807; M4 (edges swapped) the K2-N window flips.
- Compute from all six logs (`run_main.log`, `run_rerun.log`, `run_MUTATE_M1-4.log`): 2.47-2.63 s each, 15.6 s in all, one
  thread, nice 15. Files: `slr2b_screen.py`, `slr2b_screen.out` / `.json`, `slr2b_screen_MUTATE_M1-4.out` / `.json`.

Assumptions leaned on: outer baryons trace NFW (FRZ1 Bar); HGE1's beta model and stack masses (PROVISIONAL as HGE1 marks
them); TPA1 growth without gas pressure from z 100; SRH1's constant-f edges as proxies for a mass-dependent f (lenient: one
forest mass; strict: max over log M_b 8-11); K2-N read as self-similar; K2-T bounded only; MK1's KiDS ceiling over the
whole soft region. No FROM MEMORY input decides a label. Expectation against result: K4 failed at H6 (H5 survives only in
its lenient bracket at k 0.05); K3, K2-N and K6 as expected; K2-T PARTIAL as expected but tighter (one cell, at the bound).
