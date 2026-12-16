# QW26_STRUCTURE_CONTROLS — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW19–QW25 left one observational lead: a group's satellite quiescent fraction s_q predicts
form B's velocity-dispersion residual at fixed (M_ap, N) — QW24: s_q +0.0730 dex/SD, z +33.39;
robust to the finder (QW21), the aperture (QW23), the central/satellite split (QW24) and the
projected phase-space proxy (QW25); hot gas and an old-population M/L do not absorb it (QW20).
The reduced QW21 Part A specification (controls log M_ap, (log M_ap)^2, N, log N) still omits
the covariates the dispersion estimator and the regime cut depend on: the group's projected
size, its redshift, and the central tracer's share of the aperture stellar mass — plus two
same-family variables (magnitude gap, mean colour). This lane adds them to the same
finder-free measurement and re-grades s_q.

## Inputs and sample (frozen; the QW24/QW25 pipeline unchanged)

- DESI DR1 BGS groups catalogue, sha256
  `fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b` (verified by the qw18
  definitions module).
- QW18's 13,226 group centres (ra, dec, z_g); QW19's definitions module; QW21 Part A
  measurement verbatim: tracers = catalogue rows with Z_ASSIGNED_FLAG == 0; 500 kpc projected
  aperture; +-1000 km/s window about a 3-iteration re-centred median z_c; three passes of
  3 sigma gapper clipping; N_ap >= 5; 50 <= sigma_fw <= 1500 km/s; 50 Gaussian mocks
  (default_rng(21)) -> bias_fw; a group with > 10 skipped mocks is dropped.
- Residual: r_fw = log10 sigma_fw - log10 sigma_law(M_ap) - bias_fw, with
  sigma_law^4 = (4/81) G M_ap a0 and M_ap = sum_k WEIGHT_k 10^LOGMSTAR_k over the survivors.
- Regime cut: G M_ap / R_ap,rms^2 < 0.5 a0 (R_ap,rms the projected rms radius of the survivors).
- Feature s_q: WEIGHT-weighted QUIESCENT fraction of the IS_SAT survivors (QW24's definition;
  a group needs >= 1 satellite tracer). Standardised (z-score) over all kept rows.
- Footings: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2; never pooled.

## New covariates (from the same aperture survivors k; standardised over all kept rows)

- lgR = log10(R_ap,rms / kpc), and its square;
- zc  = the group's final re-centred centre redshift (QW21's 3-iteration z_c);
- cd  = central dominance = max_k(WEIGHT_k 10^LOGMSTAR_k) / sum_k(WEIGHT_k 10^LOGMSTAR_k);
- gap = log10(m1/m2), m1 >= m2 the two largest 10^LOGMSTAR among the survivors (NaN if m2 = 0);
- gr  = WEIGHT-weighted mean G_R of the survivors (NaN if any survivor's G_R is non-finite).

## Tests (per footing)

Base controls CTL = [lM = log10 M_ap, lM^2, N_ap, log10 N_ap].

- **Model S (structure)**: r_fw ~ 1 + CTL + z(lgR) + z(lgR)^2 + z(zc) + z(s_q).
- **Model A (all)**: Model S + z(cd) + z(gap) + z(gr).
- s_S, s_A = the coefficient on z(s_q) in Model S and Model A; SE by the QW18 HEALPix-pixel
  delete-one jackknife; z_S = s_S/SE_S, z_A = s_A/SE_A. Rows with a non-finite covariate drop
  from that model; n is reported.

## Words (per footing)

- **SURVIVES-STRUCTURE**: z_S >= 5 and z_A >= 5, both s > 0.
- **ABSORBED-BY-STRUCTURE**: z_S < 2.
- **ABSORBED-BY-ALL**: z_S >= 2 and z_A < 2.
- **PARTIAL**: otherwise.

The lane word is the canonical and the alt word, reported as they are (the footings differ by a
constant in r and may agree to all digits); never pooled.

## Controls

- **K0.** The QW21 Part A F4 reproduction on the canonical footing: z(F4) coefficient +0.0655,
  SE 0.0023, z +28.42, n 9854. Else VOID.
- **K1.** Permute z(s_q) 200 times (default_rng(26)) inside Model A (canonical): z >= 5 in
  0/200 and z >= 3 in <= 10/200. Else VOID.
- **T1 twin (must bite).** r_twin = r_fw - s_S z(s_q) + 0.0730 w_R, where w_R is the unit-SD
  residual of z(lgR) after OLS on [1, CTL, z(s_q)] (orthogonal to z(s_q) by construction).
  Model S on r_twin must give |z(s_q)| < 2 and z(lgR) >= 5.

## Printed only

- every coefficient and its z in Model S and Model A;
- Spearman correlations of s_q with each new covariate;
- s_q's coefficient with each new covariate added one at a time;
- the dose-response: mean r_fw in the deciles of s_q (canonical);
- the same graded numbers with F4 in place of s_q.

## Reading

Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
