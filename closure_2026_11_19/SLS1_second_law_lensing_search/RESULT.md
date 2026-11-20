# SLS1 RESULT: which galaxy property carries the early-type lensing excess? (scratch, untracked, 2026-11-19)

Criteria `FROZEN_CRITERIA.md` sha256 84cc8d1cd1eed411...; amendments A1 (462dc197..., signed neighbour term), A2
(11d0076e..., KA2 numerics and tertile null positions, forced by two failed checks in run 1, kept as
`sls1_grade_run1_KA2_fail.out`), A3 (a3eeaa29..., tertiles also matched in colour, forced by the failed tertile null in
run 2). Output `sls1_grade.out` (sha256 60b3d890...). kappa = 1/2 FITTED; not theory closed. Footings never pooled.
Adopts nothing. Nothing here says the data favour the framework.

Reproduces LTP1 (R0): late A 1.270 +- 0.207 / 1.161 +- 0.189 (10,282), early 1.766 +- 0.063 / 1.611 +- 0.058 (30,385),
bins 1-14. Type contrast A_E / A_L 1.390 +- 0.190 / 1.388 +- 0.190. Checks KA1-KA4, R0, all halves nulls, all plants and
the M_b tertile null pass; the z tertile null fails (sd of S/sigma 1.57 > 1.5), so H4 is NO VERDICT as frozen.
The halves nulls show the jackknife sigma runs about 1.25 times small; sigma below are jackknife, read them x1.25.

## Verdicts (canonical / alt)

| hyp | verdict | carrying numbers |
|---|---|---|
| H1 neighbours | CARRIES PART / CARRIES PART (f_c -0.06 to +4.49 / -0.07 to +5.64 over brackets) | see below; only the uncorrected linear bracket survives shape: f_c 0.23 / 0.29 |
| H2 speed at formation (M_b step) | NO POWER / NO POWER | early M_b tertile slope +0.30 +- 1.17 / +0.28 +- 1.06 per dex vs half-carry 1.62 / 1.29 |
| H3 hotness (sSFR proxy; no dispersion on disk) | CARRIES PART (0.20) / CARRIES PART (0.23) | A(low sSFR) - A(high) +0.312 +- 0.143 / +0.283 +- 0.131 (2.2 sigma; 1.8 after x1.25) |
| H4 type only | NO VERDICT / NO VERDICT (z null failed) | within early: env +7.95 sigma, colour +3.30, z +1.59, M_b +0.26; would read DOES NOT CARRY IT |

## H1, the law around all catalogued baryons
- Around host-free lenses the catalogue shows a DEFICIT of baryons vs background (-2.0e11 / -2.5e11 Msun per early /
  late lens, W 230), mostly at 0.6-3 Mpc; early types have a small excess inside 0.6 Mpc. KA4 background-only: d +0.004
  +- 0.004 (early), -0.003 +- 0.004 (late).
- Uncorrected linear bracket (a), W 230: neighbour / law d = +0.171 (early), +0.029 (late). Early A_tot 1.500 +- 0.054 /
  1.367 +- 0.049, chi2 14.0 / 13 (lens only 10.7): f_c 0.232 +- 0.015 / 0.292 +- 0.021. Late A_tot 1.264 +- 0.200 /
  1.155 +- 0.183. Type ratio after neighbours 1.19 (error not computed). W 460: f_c 0.224 / 0.281.
- Summed-field bracket (b): f_c 0.000 / -0.000 (W 230), -0.02 / -0.03 (W 460); cylinder edge -0.003 to -0.03.
- Flux-limit corrected brackets: F_a reaches 3.3, 6.2, 14.7, 71.7 at z 0.125, 0.225, 0.325, 0.425 (gas-rich dwarfs
  under the frozen gas formula). Corrected (a) gives f_c 4.35-4.49 / 5.47-5.64 (A_tot 0.40 / 0.37) with chi2 118-126
  for 13 dof: excluded by shape. The frozen label reads CARRIES PART only because of this bracket.
- Environment (raw M_b within 1 Mpc, |dchi| < 230 Mpc; halves matched in M_b, z, u-r): early poor 1.348 +- 0.082,
  rich 2.244 +- 0.096 (canonical; alt 1.230 / 2.049), rich / poor 1.665 +- 0.110. POST HOC, the uncorrected linear
  bracket predicts 1.836 / 1.841 (frozen corrected bracket predicts -5.7: meaningless). Against law + neighbours the
  early halves read poor 1.665 +- 0.090, rich 1.408 +- 0.060: the neighbours' own law halos remove the environment
  trend (slightly over-remove it). Late types: env halves equal (+0.011 +- 0.266), neighbours predict 1.44, so they
  over-remove there (after neighbours rich - poor -0.67 +- 0.25).

## What carries the rest (POST HOC, ungraded; law + uncorrected neighbours (a, W 230), canonical)
- Early, LePhare sSFR < -15 (zero-SF templates, 6,557): A_tot 2.302 +- 0.189 (lens only 2.564 +- 0.210).
- Early, sSFR >= -15 (23,828): A_tot 1.314 +- 0.062 (lens only 1.516 +- 0.072). Late: 1.264 +- 0.200.
- Early bluer / red halves: 1.263 +- 0.098 / 1.645 +- 0.088. Poor x sSFR >= -15 lens-only 0.956 +- 0.104.
- KiDS-N vs KiDS-S, early: 2.001 +- 0.073 vs 1.611 +- 0.061 lens only; 1.630 vs 1.372 after neighbours (a 4 sigma
  regional difference; late N / S 1.56 / 1.53 after neighbours; late KiDS-S chi2 43.7 / 13).
- Shape: early lens-only per-bin ratios 0.72-1.25 across bins 1-14, flat within errors (chi2 10.7).

## Reading
Best fit to the pattern: neighbours (H1, linear bracket, uncorrected) carry the environment-dependent part, about a
quarter of the early excess. What is left is not mass (H2 has no power across the narrow 10.75-10.99 log M_b range; the
frozen-as-written z-only slope was +1.31 +- 0.84) but stellar population: after neighbours, ordinary early types
(1.31 +- 0.06) sit beside late types (1.26 +- 0.20), and the remaining excess concentrates in the reddest / zero-SF
early types (2.30 +- 0.19). H3's proxy points the same way at 2 sigma.

**Design constraint on a second law (if the residual is physical):** it must not depend on M_b inside 10.75-11.0, must add
nothing to late types or to star-forming early types beyond about 1.3 x the law (a level shared with late types, so
possibly calibration), and must give about 1.75 x the law's signal (2.30 / 1.31) to the most quiescent ~20 % of early
types, with a flat profile from ~30 kpc to ~1 Mpc; environment must enter only through the neighbours' own law halos.
A switch on formation epoch / stellar age (H2 read through age, not mass) fits this; it is not graded here.

## Assumptions leaned on
ANNz2 photo-z and the W windows; LePhare MASS_MED + 0.15 dex (a template-class mass bias of ~0.5 dex would mimic the
zero-SF excess, since A scales as sqrt(M) in the deep regime); LePhare SFR templates (sSFR < -15 is a template class,
not a measurement); the u-r 2.0 cut; the record's gas formula (drives the corrected brackets); Baldry 2012 mass
function; neighbours' halos as infinite law objects; neighbours beyond R_h ignored; flat Om 0.3 / H0 70 distances;
Sigma_crit differences between lens and neighbour ignored; KiDS-N / S calibration equal.

## Not run, and why
- H3 dispersion arm: no dispersion, Sersic index or size for KiDS lenses on disk. SDSS DR17 velDisp (SkyServer query
  for the 127,899 specObj already listed in `_external_data/lam1_sdss_specobj_2026_11_03/kidsn.csv`, about 1 MB) would
  match only 715 host-free lenses (663 early): sigma_A about 0.43, no power. GAMA DR4 Sersic catalogue (gama-survey.org,
  size not checked) would give sizes / surface densities for the GAMA-overlap lenses (rough guess 5,000-6,000 early
  types, sigma on a half-split about 0.3): useful power. Not downloaded.
- LTP1's edge check (veto at 1.3 / 1.6 R_h) was not repeated for the splits.
- No new pair counts from the 17.7 GB shear catalogue.
