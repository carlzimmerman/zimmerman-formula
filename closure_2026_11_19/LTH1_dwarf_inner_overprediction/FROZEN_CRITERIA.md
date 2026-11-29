# LTH1: is the law's inner overprediction in dwarf rotation curves general, or specific to a few objects?

2026-11-19. TEST lane. Frozen before any residual is computed (only the input tables have been fetched and their
column layouts read). Adopts nothing. Relabels no row. kappa = 1/2 FITTED; not theory closed.

## Question

Today's lanes found the law too fast in low-acceleration systems: UGCA 320 (U320: inside 2.5 kpc the MeerKAT curve
sits on the baryons alone, law about 2x), gas-rich UDGs (FRD1), IC 1613 / NGC 147 / DF2 / DF4 (row 36). SPARC DDO 161
(the same galaxy, older VLA data) passes canonical. Is an inner overprediction a general property of dwarf rotation
curves, or of a few objects? Does it grow with spatial resolution?

## Data (public tables only; no cube reduction)

- **SPARC** (Lelli+2016): `real_research/data/sparc_data/*_rotmod.dat` and `real_research/data/SPARC_Lelli2016c.mrt`
  (D, e_D, Inc, e_Inc, Rdisk, Vflat, Q). Primary sample.
- **LITTLE THINGS** (Oh+2015, VizieR J/AJ/149/180, via the CfA VizieR mirror; `_external_data/lth1/oh2015/`, sha256
  in SHA256SUMS): `rotdmbar` (total, asymmetric-drift corrected, "Data" rows) and `rotdm` (DM only, "Data" rows), each
  unscaled by its own R0.3, V0.3. Baryons: V_bar^2 = V_tot^2 - V_DM^2 at the same radius (authors' gas x 1.4 and
  authors' stellar M/L; for the four galaxies flagged with no 3.6 micron image, baryons are gas only). Disc scale length
  R_d: Hunter+2012 (J/AJ/144/134, V band). The fixed M/L 0.5 [3.6] prior CANNOT be imposed on LITTLE THINGS (gas and
  stars are not separable from the published tables); this is a disclosed deviation.
- **MeerKAT**: UGCA 320 from U320 (observed_curve.csv, the lane's sealed baryons), reported as one object.

## Sample cut (frozen)

V_flat < 80 km/s (SPARC: V_flat from the table; if V_flat = 0, the maximum V_obs < 80), Inc > 30 deg, SPARC Q in
{1, 2}. LITTLE THINGS: V(Rmax) < 80 km/s and i > 30 deg. A galaxy enters the inner statistic with >= 2 points at
R < 2 R_d, and the inner-minus-outer statistic with >= 2 points on each side. Points with g_bar <= 0 are dropped.

## Law and twins (code as U320 / FRD1)

- Law: g = nu(g_N / a0) g_N, nu(y) = 1/2 + sqrt(1/4 + 1/y), a0 canonical 9.360324825027975e-11, alt
  1.1312035414413022e-10 m/s^2; EFC1's angle-averaged external field in the actual-field reading, e_act = 0.01 a0
  (0 and 0.05 reported).
- Newton twin: g = g_N. Constant-a0 MOND twin: same kernel, a0 = 1.2e-10, no external field.
- Record's RAR comparison: the published RAR fitting function (SLK1's "R") at 1.2e-10 (reported, not graded).
- SPARC g_N = (V_gas|V_gas| + Y_d V_disk^2 + Y_b V_bul^2) / R, Y_d = 0.5, Y_b = 0.7 (central).

## Statistic (frozen)

Residual r = log10(V_obs / V_model) per point. Reported in bins of R/R_d (0-0.5, 0.5-1, 1-2, 2-3, 3-5, >5) and
g_bar/a0 (canonical a0; edges 0.01, 0.03, 0.1, 0.3, 1, 3). Per galaxy: Delta_in = median r at R < 2 R_d, Delta_out =
median r at R >= 2 R_d. Sample statistics are over GALAXIES (each galaxy one vote), with 2000-draw galaxy bootstraps
(seed 1).

## Words (graded on SPARC, per footing; LITTLE THINGS graded the same way, separately)

- **INNER OVERPREDICTION IS GENERAL**: median Delta_in <= -0.05 dex with the bootstrap 95% upper bound < 0, AND
  median (Delta_in - Delta_out) < 0 with bootstrap 95% upper bound < 0, AND the fraction of galaxies with
  Delta_in < -0.1 dex >= 1/3.
- **SPECIFIC TO FEW**: the bootstrap 95% interval of median Delta_in includes 0 or lies above it, AND the fraction with
  Delta_in < -0.1 dex <= 1/4.
- **NO VERDICT**: anything else.
- **FRAGILE**: the word changes under any one of: Y_d 0.3 / 0.7; D -1 / +1 sigma (all galaxies together; R and V_bar^2
  scale with D, V_obs fixed); Inc -1 / +1 sigma (V_obs scaled by sin i / sin i'); beam-smearing cut (drop points at
  R < 3 x the curve's median radial spacing, a sampling proxy for 1.5 to 3 beams). For LITTLE THINGS only D, Inc and
  the cut apply.

## Resolution question (frozen)

Resolution proxy for SPARC: s = median radial spacing / R_d. Split at the sample median. Compare median Delta_in
(canonical) between high-resolution (small s) and low-resolution halves: **STRONGER AT HIGHER RESOLUTION** if the
high-res median is lower by >= 0.05 dex with the bootstrap 95% interval of the difference excluding 0;
**STRONGER AT LOWER RESOLUTION** for the reverse; else **NO RESOLVED DIFFERENCE**. Reported: LITTLE THINGS (VLA
B+C+D) vs SPARC; galaxies in both catalogues, pair by pair; UGCA 320 MeerKAT vs SPARC DDO 161.

## Checks (a known answer that fails blocks the words)

KA1 kernel by hand in SI; KA2 deep-limit v^4 = G M a0; KA3 actual-field inversion round trip; KA4 SPARC loader
reproduces the rotmod Vobs of DDO 154 row 1; KA5 LITTLE THINGS unscaling reproduces V(Rmax) of DDO 154 within 3 km/s;
mutation twin (kernel = 1) must make the law equal Newton.
