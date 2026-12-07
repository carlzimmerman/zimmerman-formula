# MGMI1 RESULT: the mixed MG-MI family has no lensing window beyond pure AQUAL; the KiDS lensing RAR rejects eta = 0.01 on both footings, so stage 3 (tilt) is not triggered

kappa = 1/2 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. Not theory closed. Adopts nothing.
Criteria: `MGMI1_CRITERIA.md` (local 65b4540d3e, origin 0f3b327357), committed and pushed alone before any eta number.
One run, no departure. Script `mgmi1.py stage2` -> `mgmi1.out` / `mgmi1.json` (about 10 min, one thread, nice 15);
twin `--mutate` -> `mgmi1_MUTATE.*`. Lean: `MGMI1.lean` exit 0, `MGMI1_MUTATE.lean` exit 1. Cell O1 of FPP1.

## Words (both footings, the same)

| gate | canonical | alt |
|---|---|---|
| S0 well-posed | WELL-POSED | same |
| S1 circular-orbit law exact (1-D) | EXACT (max residual 2.0e-15) | same |
| S2 DML matches Milgrom Eqs. 29, 36 | MATCHES MILGROM (1.0e-4) | same |
| G5 literal (M_lens/M_dyn = 1) | FAILS for every eta > 0 (= nu^-eta: 0.937 at y = 0.1, eta 0.05) | same |
| L1 G11c D1 (KiDS isolated, refit) | window eta <= 0.32 | eta <= 0.40 |
| L2 G11c D2 (matched hosts, PROXY) | window eta <= 0.33 | eta <= 0.35 |
| L3 KiDS-1000 lensing RAR (rail, Delta chi2 <= 4) | **FAILS at eta = 0.01 (+8.84)**; window eta = 0 only | **FAILS at eta = 0.01 (+7.44)**; window eta = 0 only |
| **lensing window W_L** | **[0, 0.00]: EMPTY beyond pure AQUAL** | **same** |
| Solar System (unscreened) | **FAILS UNSCREENED for every eta**: a - g_N = a0 = 9.36e-11 m/s^2 at Earth, 2557 x the bound | **FAILS UNSCREENED**: 1.13e-10, 3091 x |
| stage 3 (thin-disc tilt) | NOT TRIGGERED (frozen rule: eta_max >= 0.01) | NOT TRIGGERED |

**Plainly.** Holding the standing law fixed on circular orbits, every unit of inertia modification (eta) is a unit of
lensing taken away: M_lens/M_dyn = nu^-eta. The KiDS lensing RAR runs to g_bar ~ 1e-13 (nu ~ 30), where even eta = 0.01
moves the prediction by 0.015 dex per point, and the full covariance sees it (+8.8 / +7.4; +27 / +24 on the full range).
G11c's amplitude test alone would allow eta up to about 0.3: the RAR, not G11c, is what closes the family. The only
member left is eta = 0, which is AQUAL, the field form B's static limit already uses, and its canonical G10b tilt is
QX11's +0.170 (FAILS, unresolved). **So the mixed family cannot bring the canonical tilt under 0.15 while lensing
stays inside the record's bands: the lensing window and the tilt window do not overlap on the canonical footing.** On
alt both ends already pass G10b (AQUAL +0.090, law -0.020), so there is nothing to gain there.

## The family (stage 1)
Milgrom, arXiv:2610.21699v1 (read in full): AQUAL-like gravity div[mu_G grad phi] = 4 pi G rho (Eq. 41), inertia on
circular orbits a mu_k(a/a0) = |grad phi| (Eqs. 31-32), eta the DML scaling dimension. Milgrom fixes neither function
and says nothing about light. This lane's choice: nu_G = nu^(1-eta), nu_k = nu(y(s))^eta, so a = nu(y) g_N exactly in
1-D for every eta (S1), with Milgrom's DML exponents (S2). Assumed: light follows the gravity sector's phi. Scope: the
result covers this one-parameter split. A different split of nu into nu_G x nu_k with the same eta changes the
intermediate-acceleration shape but not the deep-regime cost (nu_G ~ y^((eta-1)/2) is fixed by eta, Milgrom Eq. 29), and
the KiDS rail points are deep (y ~ 1e-3 to 1e-1), so I expect the same answer; that was not run.

## Controls
- KL0: at eta = 0 the D1 refit reproduces V3W's committed A exactly (1.128998 / 1.034652), and nu_G = nu, nu_k = 1.
- KL1: my KiDS loader reproduces confront.py's own rail chi2 (F = 1: 84.399 / 55.556; MI: 806.561 / 809.234) exactly,
  hence its Delta chi2 +722.2 / +753.7.
- KL2: eta = 1 (pure MI, Newtonian lensing) gives Delta chi2 +694.2 / +719.1 against the record's +722 / +754 (the record
  used the old relation nu = sqrt(1 + 1/y) and the MI stress dressing); both >> 4.
- MUTATE (`mgmi1_MUTATE.out`, exit 0 = bites): M1 (lensing sees nu) moves the window to [0, 1.00] on both footings:
  BITES; M2 (nu_k = nu^(eta/2)) gives S1 residual 0.997: NOT EXACT, BITES.

## Information (not graded)
- **Profiled amplitude.** With a free +-0.3 dex coherent amplitude on the RAR, Delta chi2 is +1.6 / +3.3 / +5.0 at eta
  0.01 / 0.02 / 0.03 (canonical; alt the same to 0.1), so even that reading leaves eta <= 0.02. A straight line between
  the two measured tilt ends (+0.170 at eta 0, +0.020 at eta 1) would put eta = 0.02 at about +0.167. That is an
  interpolation, not a solve, and it is far over 0.15.
- **What light sees in the Solar System.** The anomaly a0 splits as (1 - eta) a0 in the gravity sector (light) and eta a0
  in inertia. Neither sector screens; a screening length (form B's L*) would be an added ingredient. PPN gamma, c_T and
  GW speeds are OPEN (no relativistic completion here).
- **Not graded:** non-circular orbits, pressure support, wide binaries, the external-field effect. In this family they
  need Milgrom's time-nonlocal functional U, which his paper leaves unspecified.

## Neon's addition (information; it changed no frozen criterion)
Neon's claim: the extra pull above the law tracks dispersion support; an elliptical needs about +0.21 dex and X-COP
about +0.47 dex. The record's rows:
- **Ellipticals: CONFIRMED.** QX18 (`closure_2026_11_06/QX18_elliptical_gate/README.md`, origin 76cb811401): 7 X-ray
  ellipticals (Humphrey+2006, Kroupa) "D ... **+0.210** | **+0.189**" (canonical / alt), "FAIL on both footings".
- **X-COP: CONFIRMED.** QX20 (`closure_2026_11_06/QX20_failure_ladder/README.md`, origin 41d601b6ce): "Class means (plain
  law): SPARC +0.027 / -0.001, ellipticals +0.210 / +0.189, groups (f* = 0.5) +0.264 / +0.226, X-COP +0.467 / +0.435".
- **"Tracks dispersion support": OVERSTATED.** QX20's label is "NO SINGLE VARIABLE": the miss is "a STEP between X-ray-hot
  systems and cold discs", and no continuous function of mass, speed, gas fraction, g_N, r/r_M or potential depth gives
  it. QX22 (`closure_2026_11_06/QX22_support_key/README.md`, origin 5b1ef8037b) tested a support key directly on MaNGA
  red galaxies at equal M* and sigma: "dispersion-supported red galaxies sit on the law exactly as rotation-supported
  ones do (+0.002 +- 0.045 ln)"; "A support key predicts +0.14 ln ... It is out at about 3 sigma, but not by the frozen
  rule" (word NO VERDICT). So the record finds the step in X-ray-hot systems, not in dispersion support as such.
- **No pressure coupling: CONSISTENT with the record.** QX5 (`closure_2026_11_06/QX5_cluster_terms/README.md`, origin
  8912072109), key b "matter pressure w = p/(rho c^2)": "**DEAD**: shape (rms > 0.10); groups over-boosted".
- **Bullet cluster: the record's row is not a lensing-offset kill.** CJ1 scorecard row 19
  (`closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`, origin ff652c3e84): RB1 "CONSISTENT
  [STRIPPING-DEPENDENT]", graded "DEPENDS ON AN UNTESTED ASSUMPTION": "Passes only if the subcluster's stripped gas is
  counted; nothing measures it." It is a form-B row (cold dark energy carries the collisionless mass there). The mixed
  family has no collisionless component; its lensing follows the gravity sector of the baryons, mostly the gas, so it
  would carry the usual MOND Bullet cost. That was not computed here.
- **The eta-dependent prediction for dispersion systems** was to be added only if a lensing window survived. None did,
  and in this family that prediction needs the unspecified functional U, so no row is given.

## What this does not show
- It does not close mixed MG-MI theories whose lensing is not set by the gravity sector alone (for example a metric
  sourced also by the inertia sector). Milgrom's paper is non-relativistic and does not say what light follows.
- G11c D2 is a PROXY (GH1's work file is not on disk). It did not set the window; L3 did.
- One split of nu was run (see stage 1).
