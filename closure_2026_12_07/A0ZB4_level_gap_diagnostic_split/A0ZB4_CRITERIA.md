# A0ZB4: where does A0ZB3's level gap come from? Pressure support, baryon-mass calibration, or a0 itself? (criteria, frozen before any number)

2026-12-07. The owner said "Open both", relayed by the a0(z) session. The two splits were proposed by the outside model
(Neon). This lane follows A0ZB3 (origin result 3514d69957). No new data. Adopts nothing. kappa = 1/2 FITTED.
The standing law is g^2 / (a0 + g) = g_N.

## What was known when this was written (disclosed)
- A0ZB3 primary (reading bD, R199 SED + H2 baryons, nu_std): the data sit BELOW every branch. The median level
  residual r is between -0.048 (F_can) and -0.220 (III). Flat-canonical needs a0 x 0.70. In 22 of 109 galaxies the
  baryons exceed the total (x < 1).
- By z-third, A0ZB3's r is lowest in the top third. No A0ZB4 statistic has been computed.

## Relations, and a structural fact about A0ZB3's construction (checked in K2 and K3)
- Inverting the law gives a0_emp = g_obs (x - 1) with x = g_obs / g_b. This equals A0ZB3's implied a0 under nu_std.
- Neon's levers hold at FIXED g_b: d ln a0 / d ln v^2 = 2 + 1/(x-1) and d ln a0 / d ln M_b = -(1 + 1/(x-1)).
- A0ZB3's primary (R199) sets g_b = q g_obs, where q = (1 - fDM) rho_ii is velocity-free. So in the primary:
  - x = 1/q does not depend on v;
  - d ln a0_emp / d ln v^2 = 1 exactly;
  - the mass lever is Neon's.
- The velocity lever 2 + 1/(x-1) applies only in the thin-disc row (A0ZB3 R-c, mode R198, with g_obs fixed at bD).
  That row is carried as robustness row T.

## Sample and quantities (A0ZB3 primary unless a row says otherwise)
- S has 109 galaxies, from A0ZB3's chain and code (CFG236_common, imported read-only).
- Per galaxy:
  - v_rot = v_f(R_e) / sin i;
  - sigma = sigma_f(R_e);
  - AD factor f_AD = v_c^2 / v_rot^2 = 1 + 0.92 x 1.678 sigma^2 / v_rot^2;
  - v/sigma = v_rot / sigma;
  - x = g_obs / g_b;
  - y = g_b / a0_branch;
  - f_H2 = mu_mol / (1 + mu_mol).
- r = A0ZB3's level residual, log10 g_obs - log10 [g_b nu_std(g_b / a0_branch)], defined for all 109.
- R = log10 (a0_emp / a0_branch), defined where x > 1.05 (A0ZB3's floor).
- Branches: A0ZB3's nine. These are F, D and E on each footing, III, and the LCDM proxy P anchored at each footing.
  Footings are never pooled. The LCDM proxy goes through every split, like for like.

## Split 1: pressure support (v/sigma)
- S1a: terciles of f_AD (equivalently of v/sigma, reversed). Per tercile, report the median r with a 95 % bootstrap CI
  (10,000 resamples, seed 41) and s_L (A0ZB3's definition).
- S1b: trend slope, the Theil-Sen slope of r on log10 f_AD, with a 95 % bootstrap CI (seed 42).
- Words, per branch:
  - PRESSURE-DEPENDENT (sign) if the S1b CI excludes 0, otherwise NO PRESSURE TREND.
  - ROTATION-TERCILE GAP: PRESENT if the lowest-f_AD tercile's median-r CI excludes 0, otherwise ABSENT.
- Sign convention: in R199, raising g_obs raises r. An under-set AD term therefore gives a NEGATIVE trend, with the gap
  deepening at high f_AD. An over-set AD term gives a positive trend.

## Split 2: baryon-mass calibration vs a0 offset (shape of R against x)
- On the galaxies with x > 1.05, two one-parameter models of R_j:
  - A, a0 offset: R_j = c.
  - B, mass calibration (exact form of Neon's lever): R_j = log10 [(x_j - 1) / (x_j 10^delta - 1)]. Here the analysis
    baryons are 10^delta x the true ones. The linear limit of B is -delta x/(x-1).
- Fit by least squares on R. Delta AIC = n ln(RSS_A / RSS_B); both models have k = 1.
- Words, per branch and footing:
  - MASS CALIBRATION PREFERRED if Delta AIC >= +4;
  - FLAT A0 OFFSET PREFERRED if Delta AIC <= -4;
  - NOT SEPARATED otherwise.
- Information: the fitted c and delta; the joint model A+B (R = c + B(delta), k = 2) with its AIC beside.
- S2b, reported: median R and r per tercile of y = g_b / a0_branch and per tercile of f_H2, with bootstrap CIs (seeds 43,
  44), and the Theil-Sen slopes of R on log10 y and of r on f_H2 with CIs (seeds 45, 46).
- Shape-test robustness rows:
  - X15, x > 1.5 only;
  - T, the thin-disc row (A0ZB3 R-c), where Neon's velocity lever holds.

## Overall word per branch and footing (frozen rule)
- PRESSURE is indicated if S1b is PRESSURE-DEPENDENT and the ROTATION-TERCILE GAP is ABSENT.
- MASS CALIBRATION is indicated if Split 2 prefers B.
- A0 OFFSET is indicated if Split 2 prefers A and PRESSURE is not indicated.
- One indication gives its name. Two give "MIXED: <names>". None gives UNDECIDED.
- If any planted-world control below fails, the affected word is printed with "NOT TRUSTED" and does not enter the
  overall word.

## Known-answer controls (run first; any failure prints CONTROLS FAILED and no word is read)
- K1: A0ZB3's primary reproduced: b_ii -0.238558 and all nine median r against a0zb3.json, to 1e-6.
- K2: a0_emp = g_obs (x - 1) equals A0ZB3's implied a0 (nu_std inversion), to rel 1e-9 on x > 1.05.
- K3: the levers, by finite difference (rel 1e-5):
  - at fixed g_b, d ln a0 / d ln g_obs = 2 + 1/(x-1) and d ln a0 / d ln g_b = -(1 + 1/(x-1));
  - in R199, d ln a0_emp / d ln g_obs = 1.

## Planted-world controls (F_can branch, primary geometry; 200 noisy realisations each, seed 47)
- World construction:
  - Truth: the law holds with a0_true on each galaxy's own q. Solve nu_std(y) = 1/q_true, giving g_b = a0_true y and
    g_obs = g_b / q_true. Only galaxies with q < 1 carry a root.
  - Noise: lognormal scatter on q (sigma_q = 0.10 dex) and on g_obs (sigma_g = 0.10 dex), independent. A stress row uses
    0.20 / 0.20 and is reported, not gating.
  - The real data's robust scatter of R is printed beside the planted worlds' scatter.
- P1, AD coefficient +30 %:
  - The truth uses 1.3 x 0.92 in v_c^2; the analysis uses 0.92, with the galaxy's real v_rot and sigma.
  - Pass if S1b reads PRESSURE-DEPENDENT with a NEGATIVE sign in >= 70 % of realisations, and with a positive sign in
    <= 10 %.
- P2, mass +0.08 dex: the analysis q = q_true x 10^0.08.
  - Pass if Split 2 reads MASS CALIBRATION PREFERRED in >= 70 % of realisations and FLAT A0 OFFSET PREFERRED in <= 10 %.
- P3, a0 x 0.70: a0_true = 0.70 x a0_can, with correct baryons.
  - Pass if Split 2 reads FLAT A0 OFFSET PREFERRED in >= 70 % and MASS CALIBRATION PREFERRED in <= 10 %.
  - The S1b false-positive rate in P3 is reported.
- Gating:
  - If P1 fails, Split 1's words print NOT TRUSTED.
  - If P2 or P3 fails, Split 2's words print NOT TRUSTED.

## MUTATE twin (`MUTATE=1`, separate outputs `*_MUTATE*`)
- Model B's shape is replaced by a constant, which makes it degenerate with A. This breaks the machinery.
- P2 must then FAIL: MASS CALIBRATION PREFERRED in < 70 % of realisations. If it still passes, the shape test is not
  testing the shape.

## By-hand expectations (before any A0ZB4 number)
- HE1: Split 2 on real data is NOT SEPARATED for most branches. The scatter of x near 1 is large, and 85 galaxies give
  little leverage.
- HE2: S1b shows NO PRESSURE TREND, because in R199 r responds only weakly to g_obs (lever on r between 0 and 0.5).
- HE3: P2 and P3 pass at sigma 0.10. The stress row may fail.

## Output
- `a0zb4.py` writes `a0zb4.out` and `a0zb4.json`. `MUTATE=1` writes `a0zb4_MUTATE.*`.
- Lean: `A0ZB4.lean` (decide) must exit 0, and `A0ZB4_MUTATE.lean` must exit 1.
- Run under `nice -n 15` with `OMP_NUM_THREADS=1`.
- Any departure goes in a separate DEPARTURE file, committed alone.
