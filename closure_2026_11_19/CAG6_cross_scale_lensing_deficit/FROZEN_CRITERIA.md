# CAG6 FROZEN CRITERIA: one axis for the cross-scale lensing / dynamical deficit (2026-11-19)

Lane CAG6. NOT blind: the individual deficits below were read from earlier lanes' outputs before this file was written
(ILC1, HGE1, ESH1, OCS1, CAG1, CAG3, the f22 hunt and the u10 ledger). What is frozen here is the table's row set, its
observables, its errors, the hypotheses, the statistics and the decision lines, before any row is put into a fit.
kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle. Not theory closed.
Owner's rule of engagement: assume the law is right, look for where a second law or a missing piece shows; the same rules
for LCDM. Nothing here edits a scorecard row or adopts anything.

## Question
Lensing and dynamical deficits of similar size (~0.2 dex) appear in hot, pressure-supported systems at several scales,
while cold rotating systems sit on the law. Put them on one axis and ask which pattern they follow.

## Currencies
- **L (primary): the bare law on the observed baryons** (galaxy path, McGaugh nu, `hunt_lib.nu_s`), D = log10(g_obs / g_pred)
  at the row's radius, in dex of acceleration (= dex of Delta Sigma or enclosed mass at fixed radius). This is the u10 ledger's
  currency (B). For the ILC1 lensing rows D = log10(A_law), A = the law's best amplitude (it scales g and Delta Sigma alike).
  Canonical footing graded; alt footing reported and graded separately (words per footing, never pooled).
- **R (reported): the record's predictor**: galaxy rows identical to L; cluster rows use form B (Newtonian baryons plus the
  cold dark energy share). Only four cluster entries exist in R: ESH1 HSC (+0.239 +- 0.028, central cell), OCS1 ACT x HSC D1
  (+0.147 +- 0.038), CAG1 after supported inputs (+0.143 +- 0.084), X-COP form B (CAG3 KA2 mean +0.013; rms <= 0.10).
  R is tabled and discussed, not fitted (too few rows on the cluster side).
- **LCDM (same rules)**: only rows where LCDM predicts from baryons or abundance, not from lensing-calibrated masses:
  ILC1 late / early (the four SHMR variants printed in ilc1_extra.out, central = Mos+0.00/1), eRASS1 x HSC with
  LCDM-gas (f_gas 0.131) and LCDM-HSE (x0.8) (CAG1), ACT x HSC hydrostatic B = 1 (OCS1). LCDM-cat / WL-calibrated rows
  are listed as circular. Dynamics ledger rows have no LCDM prediction without a free halo and are n/a.

## Primary row set (currency L, 19 rows; one row per duplicate group, the MEAN of the group's ledger members)
Support class: R = rotation-supported, cold; P = pressure / dispersion supported or hot-gas dominated.
| id | source | class | members (u10 names or lane) |
|---|---|---|---|
| ilc1_late | ILC1 ilc1_extra.out / HGE1 K2 | R | host-free late types, all 15 bins |
| diskmass | u10 | R | diskmass (FRAGILE: -0.011 at SPS Upsilon_K 0.60; bracket) |
| mw_kz | u10 | R | mw_kz |
| ilc1_early | ILC1 / HGE1 K2 | P | host-free early types, all 15 bins |
| atlas3d | u10 | P | atlas3d_chabrier (bracket: atlas3d_salpeter) |
| pne | u10 | P | pne_earlytypes |
| sluggs_low | u10 | P | sluggs_lowmass |
| sluggs_massive | u10 | P | sluggs_massive |
| slacs | u10 | P | slacs_lenses (strong lensing inside R_e) |
| xray_ell | u10 | P | xray_ellipticals |
| pairs | u10 | P | binary_pairs |
| kt_groups | f22 section 2, canonical N >= 10 budget C const level | P | +0.196 canonical (alt: budget C level not printed for alt; use canonical minus the canonical-alt shift of budget B, 0.228 - 0.186 = 0.042, i.e. +0.154) |
| erass1_groups | u10 | P | erass1_groups |
| lovisari | u10 | P | mean(lovisari_r2500, lovisari_r500) |
| xcop_core | u10 | P | xcop_cores |
| xcop_r500 | u10 | P | mean(xcop_0.2r500, 0.5r500, 0.9r500) |
| erass1_cl | u10 | P | mean(erass1_clusters, erass1_rich) (erass1_lowz / hiz are the same systems split by z: dropped) |
| clash | u10 | P | clash_lensing |
| bullet | u10 | P | mean(bullet_bcg1, bullet_bcg3) |

Excluded from the primary fit, reported in a secondary fit: dwarfs and UDGs (mw_ufd, m31_satellites, mw_classical_dsph,
coma_udgs, lg_field_gaspoor, lg_field_all, ngc1052_df2, ngc1052_df4, tidal_dwarfs): external-field and tidal confounds,
graded elsewhere (RT36, TSD4, LGJ1). Globular clusters (pal3, pal4, pal14, ngc2419): not galaxies. SPARC rotation curves:
the calibration set of kappa, circular here.

## Errors (frozen)
sigma_i = sqrt(sigma_stat^2 + 0.07^2). sigma_stat: ilc1_early 0.06 / 1.75 / ln 10 = 0.015; ilc1_late 0.20 / 1.02 / ln 10 =
0.085 (HGE1's A errors); kt_groups 0.10 (f22 2a: estimator-limited); every other ledger row 0.05 (no error in the source).
The 0.07 floor stands for stellar M/L and gas census.

## Observables (frozen hand table; brackets lo / hi)
- f_hot = fraction of the system's baryons inside the row's radius that sit in the X-ray (>~1e6 K) phase, as a class property:
  ilc1_late 0.15 (0.05, 0.40); diskmass 0.00 (0, 0.02); mw_kz 0.00 (0, 0.02); ilc1_early 0.30 (0.10, 0.60);
  atlas3d 0.01 (0, 0.03); pne 0.03 (0.01, 0.10); sluggs_low 0.02 (0, 0.06); sluggs_massive 0.15 (0.05, 0.30);
  slacs 0.01 (0, 0.03); xray_ell 0.15 (0.05, 0.30); pairs 0.20 (0.05, 0.50); kt_groups 0.60 (0.35, 0.85);
  erass1_groups 0.75 (0.60, 0.85); lovisari 0.75 (0.60, 0.85); xcop_core 0.60 (0.40, 0.80); xcop_r500 0.85 (0.80, 0.90);
  erass1_cl 0.83 (0.75, 0.90); clash 0.70 (0.50, 0.85); bullet 0.70 (0.50, 0.85).
  H2 is graded at the central values and at the all-lo and all-hi brackets.
- log M_b = log10 of the ledger's enclosed baryonic mass at the row's radius (u10 M_enc, mean over members in log);
  ILC1 rows: median M* (HGE1: early 7.08e10, late 5.86e10; ILC1 uses M* only). kt_groups: 11.4 (sweep median bin).
- log y = log10(g_bar / a0) at the row's radius (u10 y, mean of logs); ILC1 rows at r_rep = 200 kpc with M = M*;
  kt_groups at r = 300 kpc with M_b = 10^11.4.
- environment: iso / group / cluster (reported only).

## Models (weighted least squares on D, primary 19 rows, per footing)
M0 D = 0 | C D = a | H1 D = c P | H1b D = a + c P | H2 D = s f_hot | H2b D = a + s f_hot | H3m D = a + s log M_b |
H3y D = a + s log y.  chi2, p(chi2, N - k), BIC = chi2 + k ln N.
**Acceptable**: p >= 0.05. **Best**: lowest BIC among acceptable models.

## Decision lines (per footing)
- **H1 SURVIVES**: H1 or H1b acceptable and within BIC 2 of the best; c in [0.12, 0.30]; for H1b |a| < 2 sigma_a. Also
  reported: the within-P constant test (C on the 16 P rows only, p >= 0.05 = "P homogeneous"); H1 is not called SURVIVES
  if P is not homogeneous.
- **H2 SURVIVES**: H2 or H2b acceptable, within BIC 2 of the best, slope > 0 at >= 3 sigma, at all three f_hot brackets;
  at one or two brackets only: H2 FRAGILE.
- **H3 SURVIVES**: H3m or H3y acceptable, within BIC 2 of the best, slope nonzero at >= 3 sigma. Sign reported (a missing
  warm-hot component scaling with halo size predicts slope > 0 in log M_b and < 0 in log y).
- **H4 HETEROGENEOUS**: no model acceptable.
- If more than one of H1-H3 survives: **NOT SEPARATED (list)**; if exactly one: that one.
- Secondary fit (with dwarfs) and alt footing: reported with their own words.

## Sub-tests
- **T-LD lensing vs dynamics at matched class and radius**: (a) inner early types: slacs (lensing) - atlas3d (dynamics);
  (b) outer early types: ilc1_early (lensing) - mean(sluggs_massive, xray_ell) (dynamics); (c) cluster cores / inner:
  mean(clash, bullet) (lensing) - mean(xcop_core, xcop_0.2r500) (hydrostatic); (d) currency R: ESH1 HSC form B
  (lensing) - X-COP form B (+0.013, hydrostatic), CAG1's HSE bracket noted. LENSING EXCEEDS DYNAMICS if >= 2 of (a)-(c)
  differ by > 3 sigma with lensing higher; otherwise NO LENSING-DYNAMICS SPLIT. (d) reported with its sample caveat.
- **T-MB single missing-baryon component**: for each P row, the extra baryon factor m with nu(y(1+m)) y (1+m) =
  10^D nu(y) y (canonical a0). Global share needed = m_early x S_early + m_hot x S_hot (+ m_late x S_late), with
  S_early = 0.035 (0.025, 0.045) of cosmic baryons (stars in early types), S_hot = 0.05 (0.03, 0.08) (observed group and
  cluster hot gas), S_late = 0.03; m_early from ilc1_early, m_hot = median over the group / cluster rows, m_late from
  ilc1_late (floored at 0). Room = 0.24 - 0.065 (stars) - 0.017 (cold gas) - 0.05 (observed hot) - 0.02 (observed CGM)
  = 0.088 at f_IGM 0.76 (Connor et al. 2024, f_IGM 0.76 +0.10 / -0.11); 0.198 at 0.65; 0.308 at 0.54. (The component
  numbers other than f_IGM are hand inputs, provisional.)
  Words: ALLOWED (need <= 0.088), MARGINAL (<= 0.198), STRAINED (<= 0.308), EXCLUDED (> 0.308).
  Plus the parity condition from HGE1 (eROSITA quiescent / star-forming hot gas ratio <= 2.62 at 95 %): a single X-ray-like
  component must have m_early / m_late <= 2.62; reported.
- **T-CAL calibration**: the early-late contrast log(A_E / A_L) is calibration-free with respect to shear; report it for the
  law and for each LCDM variant. Report how much of the early-type D a Chabrier -> Salpeter M* shift (+0.25 dex in M*)
  removes on the law (deep regime: about half in dex).
- **LCDM same rules**: tabulate LCDM D for the LCDM rows; LCDM pattern words: "LCDM R ~ 0" if |D_late| < 0.1 at the central
  variant; "LCDM P deficit" if D_early > 0.1 or D_cluster(gas-anchored) > 0.1.

## Hand estimate (before the fit)
Inner early types (atlas3d, slacs, pne, sluggs_low: +0.06 to +0.09) and clusters (+0.26 to +0.54) are both P, so the
within-P constant should fail (spread about 0.4 dex against sigma ~0.086): H1 FAILS. H2 (f_hot) separates the inner early
types (f_hot ~0) from the outer and hot rows, so it should be the best; H3m positive slope may be acceptable too.
Expect H2 best or NOT SEPARATED (H2, H3m); H4 if the late-early contrast at the same M_b and the 0.5-dex cluster cores
cannot be fitted. T-LD: no split expected. T-MB: MARGINAL to STRAINED. LCDM: late types over-predicted (D ~ -0.24),
early ~0, gas-anchored clusters +0.24 (the same as form B).

## Known-answer checks (all must pass, else the words are NO VERDICT)
- KA1: ILC1's A 1.75 (early) and 1.02 (late), canonical, parsed from ilc1_extra.out and HGE1 K2 (hge1.out), agree to 0.01;
  alt 1.60 / 0.93 from hge1.out.
- KA2: ESH1's H-Z combined form B L_out, cell canonical|0.034|0.672, read from esh1_results.json = +0.2392 +- 0.0278.
- KA3: three u10 ledger rows reproduce the f22 printout (xcop_0.5r500 +0.320, erass1_groups +0.420, atlas3d_chabrier
  +0.094) to 1e-3.
- KA4: injection: D_i = 0.20 P_i exactly with the frozen sigmas -> H1 c = 0.200 to 1e-6, H1 acceptable and best.
- KA5: nu check: nu_s(0.5) = 1.97265 (the ledger kernel).

## MUTATE (must bite)
10,000 shuffles (seed 19) of (i) the class labels P/R among the 19 rows, statistic dchi2_1 = chi2(C) - chi2(H1b);
(ii) f_hot among rows, dchi2_2 = chi2(C) - chi2(H2b); (iii) log M_b among rows, dchi2_3 = chi2(C) - chi2(H3m).
BITES if the real statistic exceeds the 95th percentile of its shuffles and the shuffle median is below half the real.
A hypothesis whose mutate does not bite cannot be SURVIVES (its word becomes NO VERDICT).

## Amendments
Logged in AMENDMENTS.md with time and reason; none may change a row, an error, an observable or a decision line after the
first fit without being marked POST HOC and reported beside the frozen word.
