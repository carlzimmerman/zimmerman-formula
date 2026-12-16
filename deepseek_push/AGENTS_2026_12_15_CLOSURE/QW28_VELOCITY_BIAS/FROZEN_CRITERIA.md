# QW28_VELOCITY_BIAS — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW19–QW27 left one observational lead: a group's satellite quiescent fraction s_q predicts
form B's velocity-dispersion residual at fixed (M_ap, N) — QW24: +0.0730 dex/SD, z +33.39;
QW25 phase-space: +0.0622 (anc-only, z +26.63); QW26 Model A: +0.0539, z +14.30; QW27 Model E:
+0.0543, z +14.63 (environment survives). Gas (QW20), an old-population M/L (QW20), the finder
(QW21), the aperture (QW23), the central galaxy (QW24), the infall proxy (QW25), the structure
covariates (QW26) and the local environment (QW27) do not absorb it.

Before a second argument is written into the law, one measurement-level explanation must be
excluded: a **tracer velocity bias**. If, inside the same group, the quiescent satellites are
kinematically hotter than the star-forming ones, then a quiescent-rich group's sigma_fw is
inflated by its own member mix — and the "second argument" could be an artefact of the tracer
population rather than of the law. (Its known LCDM reading: satellite velocity bias by colour.)

## Inputs and sample (frozen; the QW24–QW27 pipeline unchanged)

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

## New measurement (from the same aperture survivors k, same clipped velocities v)

Split the survivors by QUIESCENT: quiescent = QUIESCENT > 0.5, star-forming = QUIESCENT <= 0.5.
For every group with **n_q >= 3 and n_sf >= 3** ("both" groups):

- rq = sqrt(mean(v^2) over the quiescent survivors), rs = sqrt(mean(v^2) over the star-forming
  survivors); v are the gapper-clipped velocities relative to the final centre z_c (km/s);
- **D = log10(rq / rs)** (NaN when the group is not a "both" group).

D is footing-independent (km/s ratios); it is computed once.

## Tests

- **G-A (direction, footing-free).** mean D over the "both" groups; SE by the QW18 HEALPix-pixel
  delete-one jackknife over those groups (pixel of the group centre, nside 8); z_A = mean D / SE.
  Words: **QUIESCENT-HOTTER** if mean D > 0 and z_A >= 5; **QUIESCENT-COLDER** if mean D < 0 and
  z_A <= -5; **NO-WITHIN-GROUP-DIFFERENCE** if |z_A| < 2; **PARTIAL** otherwise.
- **G-B (absorption, per footing).** On the QW27 Model E rows restricted to the "both" groups
  (D finite and all Model E covariates finite):
  **Model B = Model E + z(D)** (z(D) standardised over the kept rows); read s_B = the coefficient
  on z(s_q) and z_B = s_B/SE_B (HEALPix-pixel jackknife). Words: **ABSORBED-BY-BIAS** if
  z_B < 2; **SURVIVES-BIAS** if z_B >= 5 and s_B > 0; **PARTIAL** otherwise.
- **Combined lane word (per footing, from G-A and G-B):**
  - **TRACER-BIAS-EXPLAINS**: G-A = QUIESCENT-HOTTER and G-B = ABSORBED-BY-BIAS;
  - **BIAS-WRONG-SIGN**: G-A = QUIESCENT-COLDER and G-B = SURVIVES-BIAS;
  - **NO-VERDICT**: otherwise.

The lane word is the canonical and the alt word reported as they are; never pooled.

## Controls

- **K0.** The QW21 Part A F4 reproduction on the canonical footing: z(F4) coefficient +0.0655,
  SE 0.0023, z +28.42, n 9854. Else VOID.
- **K1.** Permute z(s_q) 200 times (default_rng(28)) inside Model B (canonical): z >= 5 in 0/200
  and z >= 3 in <= 10/200. Else VOID.
- **T1 twin (must bite).** On the Model B rows: w = unit-SD residual of z(D) after OLS on
  [1, CTL, z(lgR), z(lgR)^2, z(zc), z(cd), z(gap), z(gr), z(s_q)]. r_twin = r_fw - s_B z(s_q)
  + 0.0543 w; fit Model B on r_twin with its D column replaced by w: must give |z(s_q)| < 2 and
  z(w) >= 5.

## Printed only

- the "both" group count and the fraction of the 9,855 kept; median and mean D; the percentile
  spread of D;
- Spearman(s_q, D);
- the coefficients and z's of Model E and Model B, including z(D);
- s_q's coefficient and z in Model E restricted to the "both" rows (the like-for-like baseline);
- the same G-B numbers with F4 in place of s_q.

## Reading

Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
