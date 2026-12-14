# QW22_ANISOTROPY — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after the
commit; changes go in DEPARTURES.md.

## Why

QW21_FINDER_CONFOUNDER (02911971b1) returned CONFOUNDER-CLEARED. Finder-free, at fixed aperture
baryons, a group's line-of-sight dispersion rises with its quiescent fraction F4: +0.0655 dex per SD,
z +28.4. The last named confounder is **orbit anisotropy**. Quiescent-rich, older groups may have more
radial orbits, which changes sigma_los without any change in mass. It adopts nothing and changes no gate
word.

## The discriminant (stated before running)

- **The deep-regime virial relation.** For an isolated system in the deep regime, form B's virial
  relation <v^2>^2 = (4/9) G M a0 (3-D, mass-weighted) holds whatever the anisotropy. Averaged over
  viewing angles, the line-of-sight value is <v^2>/3. So anisotropy can move the measured sigma_los only
  through **which radii the tracers sample**.
- **What anisotropy does with radius.** Radial anisotropy (beta > 0) raises sigma_los at small projected
  radius and lowers it at large projected radius, relative to isotropic orbits at the same mass.
- **The two predictions.**
  - An anisotropy origin predicts an F4 term that is strong in the inner tracers and weak or negative in
    the outer ones.
  - A mass-like origin (more gravity at fixed baryons) predicts a positive term of similar size at both
    radii.

## Inputs (frozen)

- QW21's Part A measurement, exactly as `qw21.py` (02911971b1) builds it, re-run read-only through the
  same rules:
  - all spectroscopic galaxies within 500 kpc and +-1000 km/s;
  - re-centred three times; three passes of 3-sigma clipping;
  - N_ap >= 5; 50-1500 km/s.
  This lane re-runs that loop in its own file and keeps each group's surviving tracers.
- Footings canonical a0 = 9.3603e-11 and alt a0 = 1.1312e-10, never pooled.

## Measurement

- Keep groups with N_ap >= 10 survivors.
- Split each group's survivors at their own median projected radius (from QW18's centre): inner half
  (R <= median) and outer half. If N is odd, the median tracer goes inner.
- sigma_in and sigma_out = gapper of each half's velocities (QW21's re-centred frame).
- Bias for each half: 50 Gaussian mocks of the half's size, SD = that half's sigma, no clipping
  (seed 22). bias_x = mean log10 sigma_mock - log10 sigma_x.
- Residuals: r_x = log10 sigma_x - log10 sigma_law(M_ap) - bias_x, for x in {in, out}.
  M_ap is QW21's aperture stellar mass; sigma_law^4 = (4/81) G M_ap a0. Regime cut as in QW21.
- F4z_ap = F4_ap standardised over the kept groups.
- Fit each residual separately, OLS on all kept groups:
  r_x ~ 1 + log M_ap + (log M_ap)^2 + N_ap + log10 N_ap + F4z_ap.
  s_in and s_out are the F4z coefficients.
- Uncertainty: HEALPix-pixel (QW18 pixel) delete-one jackknife. The paired difference s_in - s_out uses
  its own jackknife SE.

## Words (per footing)

- **NO-DATA**: fewer than 2,000 kept groups.
- **ANISOTROPY-LIKE**: s_out < 0.5 s_in, and (s_in - s_out) / SE_diff >= 3.
- **MASS-LIKE**: s_out >= 0.5 s_in, s_out / SE_out >= 5 and s_in > 0.
- **UNDECIDED**: anything else.

Lane word: the per-footing words side by side, never pooled.

## Controls (failure -> NO VERDICT)

- **K1**: permute F4z_ap 200 times (seed 22). s_out / SE_out >= 5 may occur 0/200 times.
- **K2a anisotropy twin**: add +0.05 x F4z_ap to r_in and -0.02 x F4z_ap to r_out. The word must be
  ANISOTROPY-LIKE on both footings.
- **K2b mass twin**: add +0.05 x F4z_ap to both. The word must be MASS-LIKE on both footings.
- **T1**: a results file whose word disagrees with its numbers must make the checker exit non-zero.
- **K3, printed**: the stacked kurtosis of v / sigma in the lowest and highest F4 tertiles. A radially
  anisotropic population is more flat-topped (lower kurtosis) at large radius.

## Expectation stated before running

The inner and outer halves each hold about half the tracers, so each sigma is noisier. Expected:
MASS-LIKE or UNDECIDED.

## Scope

CPU only, nice -n 17. Outputs: qw22.py, qw22_check.py, qw22_results.json/.out, twin files
qw22_k2a_twin.* and qw22_k2b_twin.*, REPORT.md, DEPARTURES.md.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
