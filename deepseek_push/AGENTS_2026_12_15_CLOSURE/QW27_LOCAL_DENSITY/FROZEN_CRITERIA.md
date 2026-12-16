# QW27_LOCAL_DENSITY — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW19–QW26 left one observational lead: a group's satellite quiescent fraction s_q predicts
form B's velocity-dispersion residual at fixed (M_ap, N) — QW24: s_q +0.0730 dex/SD, z +33.39;
robust to the finder (QW21), the aperture (QW23), the central/satellite split (QW24), the
projected phase-space proxy (QW25) and the structure covariates (QW26: Model S z +25.17,
Model A z +14.30).

Open alternative not yet carried into the models: **the group's large-scale environment**.
QW18's 12-feature screen contained F10 (local group density, 2 Mpc count) and F11 (distance to
the nearest larger group); QW21–QW26 did not carry them. This lane adds both to the full
QW26 Model A and re-grades s_q: does the satellites' quiescence signal survive the group's own
local density and its nearest-larger-group distance, or is it a restatement of them?

## Inputs and sample (frozen; the QW24–QW26 pipeline unchanged)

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
- QW26 covariates, unchanged: lgR = log10(R_ap,rms/kpc) and its square; zc = final re-centred
  centre redshift; cd = central dominance; gap = log10(m1/m2); gr = WEIGHT-weighted mean G_R.

## New covariates (QW18's own definitions, unchanged; read from the qw18 definitions module)

- **F10 = local density**: the number of groups with N_all >= 3 whose centre lies within 2.0 Mpc
  projected and |dv| < 1000 km/s of the group's centre (the group itself excluded);
- **F11 = log nearest larger**: log10 of the projected distance (Mpc) to the nearest group of
  larger L_TOT within |dv| < 2000 km/s, capped at 20 Mpc.

Both standardised (z-score) over all kept rows.

## Tests (per footing)

Base controls CTL = [lM = log10 M_ap, lM^2, N_ap, log10 N_ap].

- **Model E (environment)**: r_fw ~ 1 + CTL + z(lgR) + z(lgR)^2 + z(zc) + z(cd) + z(gap) +
  z(gr) + z(s_q) + z(F10) + z(F11). (QW26's Model A plus both environment covariates.)
- s_E = the coefficient on z(s_q) in Model E; SE by the QW18 HEALPix-pixel delete-one jackknife;
  z_E = s_E / SE_E. Rows with a non-finite covariate drop from that model; n is reported.

## Words (per footing)

- **SURVIVES-ENVIRONMENT**: z_E >= 5 and s_E > 0.
- **ABSORBED-BY-ENVIRONMENT**: z_E < 2.
- **PARTIAL**: otherwise.

The lane word is the canonical and the alt word, reported as they are (the footings differ by a
constant in r and may agree to all digits); never pooled.

## Controls

- **K0.** The QW21 Part A F4 reproduction on the canonical footing: z(F4) coefficient +0.0655,
  SE 0.0023, z +28.42, n 9854. Else VOID.
- **K1.** Permute z(s_q) 200 times (default_rng(27)) inside Model E (canonical): z >= 5 in
  0/200 and z >= 3 in <= 10/200. Else VOID.
- **T1 twin (must bite).** On the Model E rows: w = unit-SD residual of z(F10) after OLS on
  [1, CTL, z(lgR), z(lgR)^2, z(zc), z(cd), z(gap), z(gr), z(s_q)]. r_twin = r_fw - s_E z(s_q)
  + 0.0730 w; fit Model E on r_twin with its F10 column replaced by w: must give |z(s_q)| < 2
  and z(w) >= 5.

## Printed only

- every coefficient and its z in Model E;
- Spearman(s_q, F10) and Spearman(s_q, F11);
- s_q's coefficient with F10 only, F11 only, and F10 + F11 added to QW26's Model A
  (coefficients and z of the added covariates printed beside);
- the same graded numbers with F4 in place of s_q;
- the dose-response: mean r_fw in the deciles of s_q (canonical).

## Reading

Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
