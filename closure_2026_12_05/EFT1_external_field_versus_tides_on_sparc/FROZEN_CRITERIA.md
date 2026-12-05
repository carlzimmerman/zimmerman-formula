# EFT1 frozen criteria: does the outer SPARC curve fall below the isolated law with the uniform external field (M/D^2), at fixed tidal strength (M/D^3)?

**Status: FROZEN 2026-12-05, committed alone, after INVENTORY.md (0848e43661) and before any residual is formed against
environment.** Append-only; changes go in DEPARTURES.md, each committed alone before use. POST HOC lane, information
only: it changes no row word and no gate word, adopts nothing, and adopts no reading of the frame question.
kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2.
Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle.

**What has been seen before this file (disclosed).** W4-15 (rho(decline slope, log e_N) = -0.250, p 0.03, the sign
opposite to an external-field origin), W4-16, CFG393 (satellites +0.03 dex above field), FCG1 / FCG2 (members minus matched
non-members +0.003 +- 0.018 dex), LCT1 Part B (satellite vs field +0.004 / +0.011; group mass no correlation; quality flag a
measurement correlation), and this lane's inventory (regressor-only numbers). No outer residual of this lane has been formed.
**Hand expectation:** from W4-15's sign I expect the slope of the outer residual on log e_N to be zero or positive (OPPOSITE
SIGN or NO UNIFORM-FIELD SLOPE), and from the inventory (table spread 0.185 dex, quoted errors 0.288 dex) I expect the
forecast power to be modest.

## 1. The three predictions, stated before any outcome

**P1, the bare law with an external-field effect** [PREDICTION given the FITTED kappa; nothing else free].
- The law g^2 / (a0 + g) = g_N, i.e. g = nu(g_N / a0) g_N with nu(y) = 1/2 + sqrt(1/4 + 1/y).
- External field by the record's algebraic prescription (U320 / FRD1 `g_law`, copied verbatim): the internal field is the
  angle average over mu in [-1, 1] of nu(|x + e mu|) (x + e mu), with x = g_N / a0 and e the kernel's Newtonian external
  field in units of a0. At e = 0 it is the isolated law exactly.
- **The input e per galaxy.** Chae's e_N is a Newtonian field of baryons (INVENTORY section 1). In the owner's actual-field
  reading (2026-11-12) the kernel's e_N solves nu(e_N) e_N = g_act / a0; for a baryon source the actual field is
  g_act = nu(e_N) e_N a0, so the reading returns Chae's Newtonian field unchanged. **PRIMARY:** e = 10^(log e_N,maxclu)
  x 1.2e-10 / a0 (per footing). **Stated variants (no word):** noclu in place of maxclu (8x smaller field); and the
  "actual-number" reading, in which Chae's number is taken as an actual acceleration and inverted (much smaller e).
- **The predicted deficit** of galaxy i: delta_i = the weighted mean, over its outer points (section 2), of
  log10 g_EFE - log10 g_iso, at Upsilon_disk 0.50 / bulge 0.70, with the grader's weights. delta_i <= 0.
- **Its expected regression slope** b_pred: the OLS coefficient on log e_N when delta_i (noise-free) is regressed on the
  design of section 3. This is what the regression should recover if the table resolved the field exactly.

**P2, form B (the adopted theory)** [PREDICTION, reading-dependent; the adopted theory does not choose; NOT ADOPTED here].
- Form B has no external-field effect: its halo is counted charge, cut only by tides (EFR1's reading of PAPER72: "There
  is no external field effect"). What decides a hosted galaxy's outer curve is the open frame question (RTS1 section 8
  item 7; XF2 NOT DECIDED; CQ2 UNDECIDED after the owner withdrew MOVE).
- **Reading REST** (a galaxy keeps the static state in its own clock; FCG1's L-PA / L-RGD; CQ2 = REST): **no deficit at
  any e_N** for any SPARC galaxy. Slope 0 against the uniform field. On this test REST and the strong-equivalence side make
  the same prediction; the test cannot separate them.
- **Reading SWEEP** (the host's clock sweeps a member moving through it: CQ2 = MOVE / FCG1's L-ACT): a group member graded
  INSIDE its host's R_3 at FCG1's primary cell is Newtonian beyond R_A = 2 G M_b / w^2; every other galaxy (field
  galaxies and group centrals, which share their own clock's flow) has no deficit. delta_B,i is computed from FCG1's
  committed member geometry (`fcg1.json`, primary cell, per footing). It is a step by membership, not a function of e_N;
  its projection on the e_N slope (b_B,sweep) is computed the same way as b_pred and reported.
- No third reading is invented.

**P3, a model that obeys the strong equivalence principle** (LCDM's haloes in GR): **slope 0 against the uniform field
at fixed tidal strength, BY DEFINITION of the principle.** No LCDM stripping prediction is computed: the tidal proxy is a
nuisance covariate with a free coefficient.

## 2. The statistic (fixed)

- Grader: QX8's loader, weights W = (V / eV)^2 (eV clipped at 1 km/s), validity mask, Upsilon grid and exact-field term T,
  imported read-only as LCT1 does (bytecode writing off). Known answer K0 reproduces LCT1's per-galaxy E0 / A0 / EB.
- **Outer points (PRIMARY):** of a galaxy's valid points at Upsilon 0.50 (radius order), the outermost max(3, ceil(n/3));
  galaxies with n < 6 valid points are dropped. **Sensitivity (no word):** valid points with g_bar(Upsilon 0.50) < 0.1 a0
  (per footing), at least 3.
- **Outer residual r_i (PRIMARY, a PREDICTION at fixed Upsilon):** weighted mean over the outer points of
  log10 g_obs - log10 g_law,iso(g_bar) at Upsilon 0.50 / 0.70 (A0, the bare law's isolated prediction).
  **Beside it:** E0 (the same plus QX8's exact-field T: form B's isolated prediction; reported, no separate word) and EB
  (exact field at each galaxy's best Upsilon over the whole curve: a FIT, reported, **no word**).
- **Internal acceleration covariate g_int:** weighted mean of log10(g_bar / a0) over the same outer points (Upsilon 0.50).

## 3. Samples and regression

- **Regressors.** U = log10 e_N,maxclu (Chae Table 3). T = T_kt = log10 sum G M / d^3 from the KT2017 groups on disk
  (`eft1_env.py`, a PROXY). Both as committed with the inventory.
- **Sample A (PRIMARY):** galaxies with U and T and >= 6 valid points (inventory: 86 before the point cut).
- **Sample C (secondary, U only):** all of Chae's 109 with >= 6 valid points; the design drops T.
- **Sample K (secondary, local proxy):** galaxies with U_kt and T_kt; U := U_kt converted to log10 of e in Chae's units
  (U_kt - log10 1.2e-10); P1's delta computed from that field.
- **Undisturbed cut (frozen, on-disk flags only, no residual looked at):** SPARC Q <= 2 AND i >= 30 deg AND NOT
  (per-side difference |v_rec - v_appr| / v_c > 0.10 where a per-side table exists: removes UGC05721 and UGC07603 if
  present). Every sample is run full and undisturbed.
- **Design (linear, PRIMARY):** OLS of r_i on [1, U, T, g_int, Q, i / 90 deg, log10 D] (Sample C: without T). The word reads
  the coefficient b on U.
- **Rank version (reported, no separate word):** the same OLS on rank-transformed (to mean 0, sd 1) variables, r included.
- **Errors:** bootstrap over galaxies, 2000 resamples (seed 20261205), sigma_b = the sd of the bootstrap coefficients.
  **Permutation null:** 5000 permutations of U within tertiles of log D of the sample (preserving the U-distance link),
  two-sided p on b.
- **Direct comparison:** OLS of r_i on [1, delta_i] (and on [1, delta_i, T, g_int, Q, i, log D], reported): slope s,
  bootstrap sigma_s. P1 expects s = 1 (if the table were exact), P3 and form B REST expect 0.

## 4. Forecast before data (the same code, before the data run, committed alone)

R = 1000 realizations per footing and sample, seed 20261205. In each: permute (U, its error, its noclu value) within
log-D tertiles, keeping every other covariate in place. Baseline y = the real r_i (curves, errors, covariates real).
- **Z (zero):** y = r_i, regress on the permuted U -> distribution of b0.
- **F1 (bare law, table exact):** y = r_i + delta_i(permuted U), regress on the permuted U.
- **F2 (bare law, independent table errors at reliability lambda = 0.5, illustrative):** truth
  U_t = mean + sqrt(0.5)(U_perm - mean); observed U_o = U_t + N(0, sqrt(0.5) sd(U)); plant delta(U_t), regress on U_o.
- **F3 (noclu is the truth):** plant delta(permuted noclu), regress on the permuted maxclu.
- **The analytic dilution line:** for independent errors, the expected slope is lambda b_pred with
  lambda = max(0, 1 - mean(e_err^2) / var(U)); the inventory gives lambda about 0 for Chae's table. Reported.
- **Separation** S = (mean b_F1 - mean b_0) / sd(b_0); also for F2 and F3 (reported). **b_BL := mean b_F1** is the slope
  the word compares with. Pure-tide plant (for the tidal words): y = r_i + beta_T z(T_perm), T permuted within log-D
  tertiles, beta_T := the sd over the sample of delta_i (F1, that footing): a tidal signal as strong per sd as P1's
  signal. S_T = mean c_T / sd(c_T under Z).

## 5. Known answers and twins (before the forecast is read; must pass before the data run)

- **K0** grader: my full-curve E0 / A0 / EB per galaxy equal LCT1's `lct1_rar_residuals_real.json` to 1e-10.
- **K1** EFE function: e = 0 gives the isolated law to 1e-12; delta <= 0 for every galaxy; at e = 10, x = 0.01 the ratio
  g / g_N is within 2 % of nu(10) (the field-dominated limit).
- **K2** shuffled U reads no slope: |mean b_0| < 3 sd(b_0) / sqrt(R).
- **K3** planted deficit recovered at its planted size: |mean b_F1 - b_pred| <= max(0.10 |b_pred|, 3 sd / sqrt(R)).
  (W4-15's planted control failed because it added a signal on top of an existing correlation; here the plant sits on a
  shuffled baseline.)
- **K4** pure tide loads on T and not on U to the extent they separate: mean c_T within 10 % of beta_T / sd(T); the mean
  leak into b is reported in units of sd(b_0); the correlation of U and T and the variance inflation are printed.
- If any known answer fails, the word for that sample reads NOT EVALUABLE (KNOWN ANSWER) unless a departure fixes the code
  before the data run.

## 6. Words (frozen numeric lines), per sample x {full, undisturbed} x footing; PRIMARY = sample A, A0 residual, outer third, linear

With b +- sigma_b (data), b_BL (F1 mean) and S (F1 separation):
- **NO POWER:** S < 2; or |b / sigma_b| < 2 and |(b - b_BL) / sigma_b| < 2. The data number is still reported.
- Otherwise, with z0 = b / sigma_b and z1 = (b - b_BL) / sigma_b:
  - **OPPOSITE SIGN:** sign(b) != sign(b_BL) and |z0| >= 2.
  - **UNIFORM-FIELD SLOPE AS THE BARE LAW PREDICTS:** |z1| < 2 and |z0| >= 2.
  - **NO UNIFORM-FIELD SLOPE:** |z0| < 2 and |z1| >= 2.
  - **BETWEEN:** same sign as b_BL, |z0| >= 2, |z1| >= 2, |b| < |b_BL|.
  - **STEEPER THAN THE BARE LAW PREDICTS** (added here so that no outcome is left without a word): same sign, |z0| >= 2,
    |z1| >= 2, |b| > |b_BL|.
- The direct comparison gets the same lines with s in place of b and s_BL = mean s under F1 (expected near 1).
- **Tidal proxy, coefficient c_T +- sigma_cT:** PROXY TOO WEAK if S_T < 2; else LOADS if |c_T / sigma_cT| >= 2 (sign
  reported), else DOES NOT LOAD.

## 7. What each word would mean, written before the data run

| word | P1 bare law | P2 form B, REST | P2 form B, SWEEP | P3 strong equivalence |
|---|---|---|---|---|
| UNIFORM-FIELD SLOPE AS THE BARE LAW PREDICTS | its predicted slope seen | its zero slope missed | compare b with b_B,sweep (a membership step projected on U); missed unless that projection matches | its zero slope at fixed T missed, unless the T proxy fails to carry the real tides (the leak a weak proxy allows) |
| NO UNIFORM-FIELD SLOPE | its slope missed, to the extent the table resolves the field (F1); under independent table errors (lambda about 0) the bare law also expects no measurable slope, so this cuts against it only as far as the table's errors are shared | consistent | consistent if b_B,sweep is within errors of 0 | consistent |
| BETWEEN | a diluted slope; consistent with F2 / F3 dilution, so neither confirmed nor missed | missed | as above | missed (same proviso on T) |
| OPPOSITE SIGN | missed | missed | missed unless b_B,sweep has that sign | missed: none of the three predicts it; points to a covariate of e_N (distance, selection, M/L) |
| STEEPER | missed (too large) | missed | as above | missed |
| NO POWER | nothing learned | nothing learned | nothing learned | nothing learned |

Tidal words: LOADS means the outer residual tracks the tidal proxy at fixed U (no prediction of sign is made by any of the
three; P3 allows it freely; for P1 and form B a tidal load is outside the law); DOES NOT LOAD means no tidal dependence at the
proxy's power; PROXY TOO WEAK means the proxy cannot carry a signal of P1's size.

Every word is POST HOC and information only. RESULT.md gives what cuts against the framework and what cuts against the
strong-equivalence side at equal strength, and never uses "confirms", "supports", "rules out", "proves", "closes",
"favours".

## 8. Compute

One process, `nice -n 17`, numpy/scipy, under 1 GB, minutes. work/ git-ignored.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
