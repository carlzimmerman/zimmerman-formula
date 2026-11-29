# KSR1 frozen criteria: red team of the KCWI stellar dispersions behind DFJ1's exclusions of form B (DF2, DF4)

2026-11-19. TEST lane, red team of the data side (owner rule: red-team the data teams' assumptions behind every failing
row). Written after reading the two KCWI papers and Emsellem 2019 (arXiv sources in `_external_data/dfj1/`), the
Baumgardt globular-cluster table and the KOA frame list (`_external_data/ksr1/`), and BEFORE any KSR1 likelihood or
re-derived dispersion is evaluated. Adopts nothing, relabels no lane, changes no scorecard word. kappa = 1/2 FITTED;
not theory closed. Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt,
graded separately, never pooled. DFJ1's code (`../DFJ1_df2_df4_joint_tracer_likelihood/dfj1.py`) is imported, not
edited; its discrete-tracer likelihood, nuisances, brackets and word rule are kept. Only the stellar terms change.

## 0. What the papers did (read from the sources)

DF2, Danieli et al. 2019 (arXiv 1901.03711): KCWI medium slicer + BH3, lambda_c 5080 A, arc-lamp resolution 14 km/s
(4800 A, R 9100) to 11 km/s (5300 A, R 11600); 9 600 s on the galaxy (8 x 1200 s in KOA), PCA sky model from an offset
field. Templates: integrated KCWI spectra of M3 and M13 taken with the same configuration (2018-04-17), so the LSF
cancels to first order. Fit 4830-5235 A, emcee, multiplicative + 3rd-order additive polynomial. Measured broadening
relative to the template sigma_meas: M3 5.8 +3.1 -4.1, M13 5.5 +2.5 -3.6 (Table 1), converted by
sigma_stars^2 = sigma_meas^2 + sigma_tpl^2 with sigma_M3 = 5.5 +- 0.3 and sigma_M13 = 7.1 +- 0.4 (Harris 1996 central
values) -> 7.9 +2.5 -3.4 and 9.0 +2.0 -2.8; quoted mean 8.5 +2.3 -3.1; samples reach 0; 95 % upper limit 11.8.
The paper itself flags that M13's dispersion is uncertain (Kamann 2014 finds it higher).
DF4, Shen et al. 2023 (arXiv 2309.08592, ApJ 957, 6): KCWI small slicer + BH2, R ~ 18 000; 34 h science + sky over
2019, 2020 (in KOA, not mentioned in the paper) and 2021; LSF 0.107 A (7.5 km/s at 4265 A) measured by fitting a solar
spectrum to the sky's scattered-sunlight eigenspectrum (arcs give 0.115-0.118 A = 8.1-8.3 km/s; arcs give 0.6 km/s
lower dispersions). Templates: two synthetic SSPs (Conroy 2018, 0.04 A, [Z/H] = -1.5, 5 and 9 Gyr), fit 4130-4400 A.
Measured line width sigma_gal = 9.67 +1.4 -0.9; then a quadrature subtraction of an assumed intrinsic stellar
broadening (rotation + macroturbulence) 5.4 +- 2.0 km/s -> sigma_stars = 8.0 +2.3 -1.9 (the number DFJ1 used).
MUSE (Emsellem 2019, DF2): 10.8 +3.2 -4.0 inside R_e, eMiles, 95 % upper limit 17.4; with systematics (spectral
domain, LSF, additive polynomials) "a full 95 % confidence interval of [0 - 21]"; sigma_inst 35-80 km/s, so this is a
measurement at 1/4 to 1/8 of the instrumental width.
No other stellar dispersion for DF4 exists (literature search 11-19, PROVISIONAL). No reduced KCWI spectra are public;
the raw frames are in KOA (`koa_kcwi_df2_df4.csv`). A from-raw re-reduction (KCWI DRP + the papers' custom PCA sky
model, plus the M3 / M13 template frames) is out of scope for this lane and is NOT attempted; section 2b replaces it
by a forward model of the line-width likelihood, stated as such.

## 1. The instrument-independent ceiling (computed first, reported)

The data fix the total observed line width W. For DF4 W^2 = LSF^2 + sigma_gal^2; no LSF error can raise sigma_gal above
W (LSF -> 0). For DF2 the measured broadening is relative to a template taken with the same instrument; an LSF that
differs between the template epoch and the galaxy epoch by dL^2 = LSF_tpl^2 - LSF_gal^2 shifts sigma_meas^2 by -dL^2;
the extreme is LSF_gal -> 0. KSR1 reports, per galaxy, the largest sigma_stars the published central values and
upper errors allow at LSF -> 0, against form B's aperture prediction.

## 2. Stellar-term variants (each replaces DFJ1's split normal; everything else as DFJ1 central)

Each stellar term is written as a monotone map u(sigma_model) in units of the published error, with the observation at
u = 0 and ln L = -u^2 / 2 (Gaussian noise) or the Student-t form where stated. Mocks for p_B draw u_obs = u(sigma_model)
+ noise of the same family. The lambda scaling of DFJ1's p_B statistic multiplies sigma_model before the map.

- **P0 (DFJ1 as run)**: split normal on sigma_stars (DF2 8.5 +2.3 -3.1; DF4 8.0 +2.3 -1.9).
- **(a) Published-posterior structure** (the exact posteriors are not public; this rebuilds them from the
  published per-template quantities):
  - DF2: per template t in {M3, M13}: sigma_meas,model = sqrt(max(sigma_model^2 - sigma_t^2, 0)) with Harris sigma_t;
    split normal in sigma_meas with Table 1's errors (M3 5.8 +3.1 -4.1; M13 5.5 +2.5 -3.6). Words for M3 and M13 are
    computed separately; the variant's word is the one more favourable to form B.
  - DF4: sigma_gal,model = sqrt(sigma_model^2 + b^2), split normal in sigma_gal 9.67 +1.4 -0.9, with b marginalised
    over N(5.4, 2.0) truncated at 0 (21 nodes) inside the likelihood.
- **(b) Re-derived dispersions** (this lane's corrections to the data teams' assumptions):
  - DF2: template dispersions replaced by Baumgardt's central values (catalogue column sig0): M3 8.2, M13 8.9 km/s
    (the KCWI field on each cluster, about 1 pc at 7-10 kpc, lies inside the core radius 1.0 / 1.75 pc, so the central
    value applies). Error tail: the forward-model (FM) likelihood of section 2b-FM, not the split normal.
  - DF4: b = 0 (no intrinsic-broadening subtraction: the sky-solar LSF already carries solar rotation and
    macroturbulence; the SSP templates do not, so b > 0 is physical, but b = 0 is the form-B-favourable bound because
    b enters the model in quadrature) and the FM tail. b = 5.4 +- 2 is variant (a).
  - **2b-FM forward model of the line-width likelihood**: a synthetic absorption-line forest (lines at random
    wavelengths, density 0.5 per A, depths exponential with mean 0.08, intrinsic width 0) over the fitted range, sampled
    at 0.1 A (DF2) / 0.05 A (DF4), convolved to the template width (DF2: sqrt(LSF^2 + sigma_t^2) with LSF 12.5 km/s;
    DF4: LSF 7.5 km/s), "Asimov" data at the published central broadening, model profiled over a free additive
    constant and a free line-strength amplitude (linear least squares). Delta chi^2(sigma) is scaled so that
    Delta chi^2 = 1 at the published upper 1-sigma error; u = sign * sqrt(Delta chi^2). 20 random forests; the median
    u curve is used, the forest-to-forest spread is reported. The lower side comes out of the model (reported against the
    published lower errors; not a gate).
- **(c) Inflated LSF systematics** (on top of (b)):
  - DF2: dL^2 = LSF_tpl^2 - LSF_gal^2 with LSF_gal smaller than LSF_tpl by 10 % and 20 % (LSF 12.5 km/s):
    sigma_meas,model^2 = sigma_model^2 - sigma_t^2 - dL^2.
  - DF4: true LSF smaller than the 7.5 km/s used by 10 % and 20 %: sigma_gal,model^2 = sigma_model^2 + b^2 -
    (7.5^2 - LSF_true^2).
- **MUSE stars (DF2)**: central as DFJ1 (10.8 +3.2 -4.0). Under (b) and (c) the MUSE upper error is inflated to Emsellem's
  systematics interval (upper error (21 - 10.8) / 1.96 = 5.2 km/s), because a 1 % LSF error at sigma_inst 60 km/s moves a
  10 km/s dispersion by about 8 km/s.

Secondary edges (FRAGILE only): Student-t (nu = 3) noise on the (b) map (heavy tails); DF2 LSF_gal -> 0 relative to the
template (the ceiling of section 1, dL^2 = 12.5^2); DF4 LSF 30 % smaller; MUSE stars dropped; DF2 KCWI aperture
replaced by the union footprint of the 8 science pointings in KOA (box 20.4" x 16.5" and 16.5" x 20.4" orientations).
Reported only: "max swing" = (b) + 20 % LSF + t3 tails + MUSE dropped + Upsilon_V 1.2 + beta -0.5, all at once.

## 3. Aperture

Form B's luminosity-weighted sigma in each KCWI field is DFJ1's aperture_sig (Jeans, anisotropy beta from DFJ1's
bracket -0.5 / 0 / +0.5), printed per galaxy with its radial profile sigma_B(R) at 0.1, 0.25, 0.5, 1 R_e (central rise).

## 4. Words (per galaxy, per footing; DFJ1's word rule for each variant)

DFJ1 word per variant: FORM B EXCLUDED (LR < 1/100 and p_B < 0.003), DISFAVOURED (LR < 1/10, p_B < 0.05), NO VERDICT.
KSR1 word per galaxy (primary variants = (a), (b), (c) at 10 % and 20 %):
- **EXCLUSION STANDS**: every primary variant gives FORM B EXCLUDED.
- **WEAKENS TO DISFAVOURED**: at least one primary variant gives DISFAVOURED and none NO VERDICT.
- **NO VERDICT**: at least one primary variant gives NO VERDICT.
- **FRAGILE** is appended if the word would change at any one secondary edge.
p_B: 2000 mocks per primary variant, 1000 per secondary edge (DFJ1's statistic and seeds scheme).

## 5. Known-answer tests (before any word)

- KS1: P0 through KSR1's code reproduces DFJ1's central ln LR (DF2 -26.06 / -29.83; DF4 -15.21 / -17.05) within 0.02.
- KS2: (a) reproduces the papers' derived numbers: DF2 per-template sigma_stars medians 7.9 / 9.0 within 0.3 and the
  sigma_meas -> sigma_stars upper 1-sigma ends 10.4 / 11.0 within 0.3; DF4 sqrt(9.67^2 - 5.4^2) = 8.0 within 0.1.
- KS3: FM calibration: Delta chi^2 = 1 at the upper error by construction; the FM curve is monotone on each side.
- Mutation (`--mutate`): the stellar map made independent of sigma_model must give the stars-only (S6 / S2) ln LR = 0
  to 1e-9; it must bite (move the central ln LR).
If KS1 or KS2 fails, no word is written (STOPPED AT KS).

## Amendment K1 (2026-11-19, written before any KSR1 code existed or any number was computed by code)

Hand arithmetic while drafting the code: the M13 upper end through the Harris transform is sqrt(8.0^2 + 7.1^2) = 10.70,
0.30 below the paper's 11.0, at the KS2 tolerance edge (the paper's ends are percentiles of transformed samples that
also carry the template-dispersion error, so they need not map exactly). KS2's tolerance for the two upper ends is set
to 0.4; the medians keep 0.3. Nothing else changes.
