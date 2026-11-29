# MWQ1 FROZEN CRITERIA: the framework's Milky Way + LMC line against the relaxed-quadrant M_vr mass (DESI DR1 BHBs)

2026-11-19. TEST lane. Adopts nothing, relabels nothing (MWM1, RAW1, LMC1, RFX1, RRL2, EFC1 keep their labels),
does not edit the scorecard or any other lane's files, registers nothing. Written before any script of this lane
and before any graded number of this lane was computed or read (beyond the abstract value below).

## 0. Question

Beraldo e Silva et al., arXiv:2611.21732 (2026-11-16), "The meaning of Milky Way mass estimates in the presence of
the LMC", apply a radial-velocity-only power-law estimator M_vr (their eq. 3, from Watkins et al.'s eq. 16) to
DESI-MWS DR1 BHB stars in the relaxed quadrant l > 0, b > 0 (their octants 7 and 8), 50 <= r <= 60 kpc, and quote
the TOTAL Milky Way + LMC mass inside 60 kpc. Does the framework's line (baryons only, no dark matter, nu kernel,
canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10 m/s^2, side by side, never pooled), with the LMC added, reproduce
it? And does this number relieve MWM1's "canonical sits low" reading?

## 1. What is known beforehand (disclosed; NOT blind)

Read before writing this file: the abstract (M(<60 kpc) ~ 7.5 +3.0 / -2.2 e11 Msun, MW + LMC), and Sections I-III,
IV.1-IV.5 and V.1-V.3 in full (methods and N-body tests; no DESI mass number). From those:
- "Total MW+LMC mass" in the N-body tests is the Galactocentric enclosed mass of all particles, MW plus LMC, inside
  the sphere of radius r about the MW centre (Fig. 11 caption: LMC mass profile "with respect to the MW center").
  So at 60 kpc it includes the part of the LMC inside that sphere (LMC at about 50 kpc).
- The tracers are MW dark-matter particles; the simulated MW is a Hernquist DM halo (1.57e12) plus bulge and disc;
  LMC haloes 0.8 / 1.8 / 2.5e11 (LMC1, LMC3 fiducial, LMC4). The calibration is therefore LCDM-type (particle halo).
- M_vr(r_out) = (alpha + gamma - 2 beta) r_out^(1 - alpha) <v_r^2 r^alpha> / G. alpha = 1 - dlnM/dlnr is the total-
  mass slope; with data, alpha is ASSUMED: "we set either alpha = 1 or alpha = 0.5" (alpha = 1 is the outer-NFW
  value). gamma from star counts with footprint volumes (Appendix A); beta from a maximum-likelihood error
  deconvolution: sigma_r 92.5 +/- 4.5, sigma_theta 84.5 +/- 18.1, sigma_phi 93.8 +/- 21.6 km/s, beta 0.07 +/- 0.29
  (all 131 stars at 50-60 kpc after Sgr removal, 245 before; octant split not yet read).
- Sample: 4,161 BHBs (SURVEY main, PROGRAM bright, RVS_WARN 0, Gaia proper motions), Sgr removed by |B~| cut on
  Belokurov stream coordinates over Hernitschek distance tracks, 50 <= r <= 60 kpc.
NOT read when this was frozen: Section V.4 (the mass table, gamma value, which alpha is the headline, any other
radius, octant-7/8 star counts), Sections VI-VII, Appendices A-B.

From the record: MWM1 (canonical census line at 60 kpc 4.353e11, alt 4.751e11, Newton 0.666e11; DESI DR2 NIMBLE D(60)
= 5.328e11, z -1.46 / -0.83); LMC1 / RFX1 (framework LMC: baryons 3.2e9 = stars 2.7e9 + gas 5e8 x 1.33, assessed
error 25 per cent; effective dynamical mass M_eff central 2.5e10, bracket 1.6e10-4e10, "EFFECTIVE-MASS BRACKET, NOT A
FIELD SOLUTION"); EFC1 / MWM1 external-field convention (owner's actual-field reading; at 50-80 kpc the field factor
is 1 to 3e-5, so the no-field line is used).

**Hand estimate (written now).** Census canonical at 60 kpc 4.35 plus the framework LMC (about +0.1) = 4.45; vs 7.5
with a lower error of about 0.15 dex: z about -1.5, PASS. Alt about -1.2. The NFW reference (McMillan 2017 halo plus
an LCDM LMC) is about 6-7e11: PASS. Newton about 0.7e11: STILL FAILS LOW by about 1 dex. So the number has power
against Newton only; it will not separate the framework from LCDM. If the headline uses alpha = 1, re-deriving it at
the framework's own slope (alpha about 0.1, a nearly flat curve) LOWERS the data by about 10-15 per cent and moves it
toward the line. Expected: PASSES both footings, not separating; no relief of MWM1 (the error is 3x MWM1's).

## 2. Inputs (data only; untracked; sha256 recorded by the script)

| file | source |
|---|---|
| `_external_data/mwq1/2611.21732.html` | arxiv.org/html/2611.21732 (v1), sha256 0c420af141e18c7a5118951a5a826f28c074387e08b83b2429ad10826cac4795 |
| `_external_data/desi_dr1_mws_bhb_v1.0/MWS_BHB.fits` | DESI DR1 MWS BHB VAC (already on disk from RAW1 / LMC1), optional re-run only |
| `closure_2026_11_12/RAW1_halo_stars_direct/raw1_model.py` | the framework census line and baryon model, loaded read-only (the same file MWM1 loads) |

Published numbers used are transcribed by hand into `mwq1_published_numbers.csv` (value, where in the paper), after
this file is frozen, and before the script's first graded run.

## 3. Graded data (one radius unless the paper reports more)

- **Primary graded radius: 60 kpc**, the paper's DESI number for l > 0, b > 0 (octants 7 + 8), M_vr, MW + LMC.
  If V.4 reports M_vr for the same quadrant at other r_out values, they are graded by the same rule and listed;
  the row word then covers all of them. Values for other octants / all-sky / M_v are REPORTED ONLY (the paper's own
  N-body tests say they are biased), except as NO VERDICT trigger T2 below.
- **Which alpha.** The published value is graded at the alpha the paper used for it. Because the estimator's
  answer depends on the ASSUMED slope, the record's raw-vs-framework-native rule applies: each model is ALSO graded
  against the data re-derived at THAT MODEL'S OWN alpha (self-consistent reading):
  M_data(alpha_m) = M_pub x [(alpha_m + gamma - 2 beta) / (alpha_p + gamma - 2 beta)] x K(alpha_m, alpha_p),
  K = <v_r^2 (r / r_out)^alpha_m> / <v_r^2 (r / r_out)^alpha_p>, evaluated (a) from the stars if the optional re-run
  works, else (b) with v_r^2 uncorrelated with r within the shell and r distributed as n(r) r^2 with n ~ r^-gamma on
  50-60 kpc. gamma and beta are the paper's (raw-derived from counts and the deconvolution). The fractional errors of
  the published value are carried unchanged.
  alpha_m = 1 - dlnM_m/dlnr at 55 kpc, from each model's own M(<r) (finite difference 50-60 kpc), including its LMC.
- **The framework-native row (alpha_FW, per footing) is the PRIMARY graded row.** The as-published row is graded
  too and is a NO VERDICT trigger (T1).

## 4. Model lines (masses in 1e11 Msun, Galactocentric sphere, r = 60 kpc)

- **FW census** (primary) and FW rc (reported beside it): `raw1_model.py` exactly as MWM1 uses it (MWM1's `M_line`
  recipe: interpolated census stars + cold gas, nu(y) = 1 / (1 - exp(-sqrt y)), standing a0 via a0_mult, no field).
- **The framework's LMC, primary (L-B, baryons before nu):** the LMC's baryons M_bL = 3.2e9 Msun (25 per cent error)
  added to the enclosed baryons before the kernel, times f_b(r) = the fraction of an LMC Plummer sphere (scale 2 kpc)
  centred at r_LMC = 50.0 kpc from the MW centre that lies inside the Galactocentric sphere of radius r
  (Monte Carlo, fixed seed). This is the monopole reading: a tracer in the relaxed northern quadrant, about 90-100
  kpc from the LMC, sees the combined baryons through one kernel.
- **LMC bracket (L-E, linear add of the effective mass):** M_FW,MW(r) + f_e(r) x M_eff, M_eff = 1.6e10, 2.5e10,
  4e10 (LMC1's bracket), f_e for a Plummer of scale 5 kpc (LMC1's softening). A different row word under any of the
  three -> FRAGILE.
- **Newton twin:** baryons only (census) + LMC baryons f_b x 3.2e9; alpha_N from its own profile (about 1).
- **LCDM / NFW reference (reported, graded by the same rule, never a word for the framework):** McMillan 2017 best
  fit: census baryons (raw1_model, Newtonian) + NFW halo rho0 = 0.00854 Msun/pc^3, r_s = 19.6 kpc; plus an LCDM LMC:
  Hernquist M = 1.0e11, 1.5e11 (central), 2.0e11 total, scale 10.4, 15, 20 kpc respectively (bracket from the
  1-2e11 literature range), at 50.0 kpc, enclosed fraction f_H(r) by the same Monte Carlo. alpha_LCDM from its own
  profile. The LCDM reference "separates" from the framework only if their words differ (one PASS, one LOW / HIGH).

## 5. Statistic and words

- Pull in log10 M at each graded radius: z = (log10 M_model - log10 M_data) / sigma, sigma = sqrt(s_D^2 + s_M^2),
  s_D = the published log error on the side facing the model (log10(1 + up/M) above, -log10(1 - dn/M) below),
  s_M = model uncertainty: FW, half the |log10| change for baryons x 1.1 vs x 0.9 (MW and LMC baryons together),
  plus the LMC error 25 per cent (L-B) in quadrature; Newton the same; LCDM s_M = 0 (its LMC bracket is reported).
- Per radius: PASS |z| <= 2, HIGH z > 2, LOW z < -2.
- Row, in order:
  1. **NOT EVALUABLE** if V.4 gives no M_vr value for l > 0, b > 0 (or no error) at any radius.
  2. **NO VERDICT** if the row word (pass vs fail) differs between the primary (framework-native alpha) and
     T1 the as-published alpha value; or T2 the paper's other quadrant / estimator value if V.4 quotes one as an
     equally valid alternative for the MW + LMC mass (not ones the paper calls biased); or T3 the alternative
     assumed alpha (1 vs 0.5) the paper reports.
  3. **PASSES** if every graded radius PASSES.
  4. **STILL FAILS [radii, LOW/HIGH]** otherwise.
- **FRAGILE** appended if any bracket changes the row word: B1-B3 the L-E LMC bracket (1.6, 2.5, 4e10); B4 LMC
  baryons x 0.75 and x 1.25 (two brackets); B5 hot gas (Miller and Bregman 2015, 4.3e10 (r/250)^1.5, as MWM1 B8)
  added to baryons; B6 alpha_FW evaluated at 60 kpc instead of 55 kpc; B7 K evaluated by the other route ((a)/(b)).
- A PASS is a HIT, not a pass of the theory; it awaits an independent re-grade.
- **Power statement (reported):** the minimal factor by which the framework line would have to be off to be LOW
  (i.e. the 2-sigma reach in mass), and whether Newton and LCDM rows differ from the framework's.

## 6. MWM1 relief question (one word, reported)

MWM1's canonical tension is that the census line sits below DESI DR2's halo-free curves (z -1.46 at 60 kpc). The
MW-only mass implied here is M_MWonly = M_data(alpha_FW) - M_LMC,FW(<60) (framework LMC, L-B). Delta = log10
M_MWonly - log10 D_MWM1(60), sigma_Delta = sqrt(s_D^2 + MWM1's sigma at 60 (0.060 dex)^2).
- **RELIEVES** if Delta < 0 and |Delta| / sigma_Delta >= 1 and canonical's z here is >= -1 (data lower than DR2's,
  line closer).
- **WORSENS** if Delta > 0 and Delta / sigma_Delta >= 1.
- **NO POWER** otherwise (the new number cannot move MWM1's reading).
The same is stated with the LCDM LMC subtracted (reported only).

## 7. Known answers (the script stops before any word if one fails)

- KA1 MWM1 reproduced: census line at 60 kpc canonical 4.353 and alt 4.751, Newton 0.666 (each within 2e-3), using
  raw1_model.py and MWM1's recipe and standing a0.
- KA2 SI: M = g r^2 / G with G 6.674e-11, kpc 3.0857e19 m, Msun 1.989e30 kg equals raw1_model's M_of_g at 60 kpc to
  1e-9; the published 7.5e11 at 60 kpc converted to v_c = sqrt(GM/r) printed (expect about 232 km/s).
- KA3 NFW reference: the McMillan 2017 halo mass inside 60 kpc computed two ways (analytic NFW and numeric shell
  integral) agrees to 1e-4.
- KA4 Monte Carlo fractions: f -> 1 for r = 200 kpc and f -> 0 for r = 20 kpc (within 1e-3), and f(50 kpc) within
  0.05 of 0.5 for a point-like (scale 0.1 kpc) LMC.
- KA5 the estimator: on a synthetic power-law tracer set (gamma 3.5, beta 0.1, isotropic Gaussian v_r with
  sigma_r^2 ~ r^-alpha in a potential of slope alpha = 0.5) M_vr recovers the input mass within 3 per cent.

## 8. Twins and mutations (reported; a failure is stated in RESULT, it does not stop the run)

- TW0 null twin (must not bite): data replaced by the FW census + L-B line itself, same s_D: PASS.
- MU1 (must bite): framework mass x 0.5: LOW on both footings (tests that the error bar is not infinitely wide).
- MU2 (must bite): data x 3: framework LOW on both footings.
- The Newton twin is the power check against "no extra mass": it must be LOW for the gate to have power at all.

## 9. Optional re-run on the public VAC (only if it fits in about 30 minutes; never graded on its own)

Reproduce the paper's selection from `MWS_BHB.fits` (main / bright / RVS_WARN 0 if the column exists, Gaia proper
motions, Sgr removal by |B~| as RAW1's sgr_lat_lon with the paper's threshold, 50 <= r <= 60 kpc, l > 0, b > 0),
compute v_r with the RAW1 solar frame, deconvolve sigma_r (ML, per-star v_r error from the proper-motion covariance),
and evaluate M_vr with the published gamma and beta at alpha_p and alpha_FW. Reported as a check of the published
number (agreement within its error = REPRODUCED) and used only for K route (a) in section 3. Never replaces the
published value in the grade.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
