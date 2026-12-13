Carl's decision (2026-12-13). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

# SNL1 FROZEN CRITERIA: the stellar mass scale form B needs on the nearby SNELLS lenses, against SLACS

Written before any SNL1 script or number. The cold component is cold dark energy, a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 m/s^2 and alt a0 = 1.1312e-10 m/s^2, graded separately and never
pooled. Inputs: `snl1_inputs.csv` (sources in `SNL1_SOURCES.md`). No network in phase 2.

## 0. Question

The SNELLS lenses (z 0.03 to 0.07) have Einstein radii at 0.25 to 0.7 R_e, so the lensing mass is mostly stars. What
stellar mass scale alpha_B (relative to the authors' Kroupa reference) does the law alone need to reproduce each
published aperture mass, and is it the scale the law needs on SLACS (SLX1)?

## 1. Method carried over from SLX1 (closure_2026_12_11/SLX1_strong_lens_fdm/)

- Law: nu_B(y) = 1/2 + sqrt(1/4 + 1/y), y = g_N/a0 (SLX1 FROZEN_CRITERIA.md line 15; slx1.py line 26-27).
- Stars: spherical Sersic n = 4, Prugniel-Simien 3-D, Ciotti-Bertin b_n, exact projected Sersic mass (FROZEN line 39-41;
  slx1.py line 80-82). Law on the stars only; no gas, no cold-dark-energy charge inside R_E, no external field
  (FROZEN line 34-38, 49-50).
- Lensing: the law's enclosed mass nu_B M_b projected along the line of sight into the cylinder R, out to 3 Mpc
  (FROZEN line 44-48; slx1.py `cyl` and `boost`, line 83-91). Boost B = M_dyn,2D(<R)/M*_2D(<R).
- SNL1 copies slx1.py lines 80-92 (stars, `cyl`, `boost`, `yE`) unchanged.

## 2. What is computed (per lens, per footing)

- Reference stellar mass inside the aperture: M*_ref = Upsilon_ref x L_ap (Kroupa, the authors' reference). Total
  reference stellar mass for the profile: M*_ref / M2D(R_ap/R_e). Where `e_Yref` is blank (C18a rows), the error is
  S15's fractional error 0.12/1.47.
- alpha_B: the root of alpha x M*_ref x B(alpha x M*_tot,ref; R_e, a0, R_ap) = M_ap, bracketed in [0.05, 5].
- Error on alpha_B: linear propagation with numerical derivatives of e_M_ap, e_L_ap and e_Yref (independent).
- Control 1 (stars only, no addition): alpha_0 = M_ap / M*_ref, same errors.
- Control 2 (authors): alpha_rep = (M_ap - M_DM) / M*_ref must equal alpha_auth within e_alpha_auth (check K0b).
- Per-lens pull at fixed scale, mirroring SLX1's pull: z_s = (M_pred/M_ap - 1)/e_rel with M_pred = s M*_ref B(s M*_tot),
  e_rel the quadrature sum of the three relative errors, for s = 1 (Kroupa) and s = 1.55 (Salpeter, S15 Sect. 4).
- SNELLS sample: inverse-variance weighted mean of alpha_B over the primary rows (4 lenses), its error e_mean; the
  unweighted mean beside.

## 3. What it is compared with

- SLACS scale. SLX1 did not compute a scale; it graded f_DM. Its numbers that fix it: median M_pred/M_E at Auger's
  stellar masses, V band, RESULT.md line 27-30 (canonical Chabrier 0.537, alt Chabrier 0.559, canonical Salpeter
  0.857, alt Salpeter 0.884), words line 12-15 (Chabrier UNDER-PREDICTS both footings; Salpeter MATCHES, BAND-SENSITIVE).
- SNL1 recomputes the SLACS scale on the same committed table (`real_research/data/slacs_auger2009_lenses.tsv`, SHA-256
  as SLX1 FROZEN line 22-23), same 70-lens sample, V band, Auger's cosmology (FROZEN line 29-30): per lens alpha_S,i is
  the root of F_c x alpha x B(alpha x 10^logMc) = 1 (SLX1's estimator, FROZEN line 55-57). alpha_S = median over
  lenses; e_S = standard deviation of 4000 bootstrap medians (seed 20261211, as slx1.py line 118-119).
- Reference conversion. Primary: Chabrier = Kroupa (factor 1). Variant V7: through Salpeter on both sides,
  alpha_S,Kroupa = alpha_S,Chabrier x 1.55 / r_A, with 1.55 the Salpeter/Kroupa factor of S15 (Sect. 4) and r_A the
  median of 10^(logMs - logMc) in Auger's table. Kroupa = 1; Salpeter = 1.55 (S15).

## 4. Words (per footing; primary band and rows; frozen now)

sigma_tot = sqrt(e_mean^2 + e_S^2 + 0.10^2), 0.10 the systematic S15 quote on the SNELLS mean alpha (Table 3).
D = alpha_S - mean alpha_B.

| condition | word |
|---|---|
| abs(D) <= 1 sigma_tot | **ONE SCALE FITS BOTH SAMPLES** |
| D > +3 sigma_tot | **SCALES DIFFER** (SLACS needs the heavier scale) |
| D < -3 sigma_tot | **SCALES DIFFER** (SNELLS needs the heavier scale) |
| otherwise | NOT SEPARATED |
| fewer than 3 primary rows pass K0a-K0b, or a check K0c-K0e fails | NOT EVALUABLE (reason listed) |

Per lens, e_i = sqrt(e_alpha_B^2 + e_S^2 + (0.15 alpha_B)^2), 0.15 the per-lens systematic C18b quote on alpha:
**BELOW THE SLACS SCALE** if alpha_S - alpha_B > 3 e_i; **ABOVE THE SLACS SCALE** if alpha_B - alpha_S > 3 e_i;
**WITHIN THE SLACS SCALE** if abs(alpha_S - alpha_B) <= e_i; else NOT SEPARATED.

Per lens at fixed scale, SLX1's words on z_s (FROZEN line 76-82, without the bootstrap, which needs N >= 30):
z_s > +1 **OVER-PREDICTS**; z_s < -1 **UNDER-PREDICTS**; abs(z_s) <= 1 **FORM B MATCHES SNELLS M(<R) (Kroupa / Salpeter)**.

## 5. Checks (before any word is read)

- K0a geometry: Sigma_cr x pi R^2 from z_lens, z_src, theta_E and WMAP7 equals M_ap within 5% for rows whose mass is
  inside the Einstein radius (SNL-0, J0403, both V1_S15 rows). C18a rows (aperture mass at R_ap != theta_E) are reported,
  not checked.
- K0b authors' control: abs(alpha_rep - alpha_auth) <= e_alpha_auth in every row.
- K0c Newton: nu = 1 gives alpha_B = alpha_0 to 1e-6 in every row.
- K0d SLX1 reproduction: at alpha = 1 the recomputed SLACS medians of F x B (V band) equal RESULT.md line 27-30
  (0.537, 0.559, 0.857, 0.884) within 0.002.
- K0e projection: SLX1's K0c (projected / exact Sersic at R/R_e 0.3, 0.6, 1, 2 within 3%).

## 6. Assumptions that could move the answer, and declared variants (each gets its own words; primary stands)

- V1 Einstein-mass method: S15 ground-based masses for SNL-1/2 (`V1_S15` rows) instead of C18a HST masses.
- V2 sample: the three SNELLS lenses only (drop J0403).
- V3 stellar profile: Sersic n = 3 and n = 6 on the SNELLS side (SLACS stays n = 4, as SLX1).
- V4 effective radius and colour gradients: SNELLS R_e x 0.7 and x 1.4.
- V5 line of sight cut at 20 Mpc, both samples (SLX1 B4).
- V6 reference population: S15's CvD12 spectral-fit Upsilon_ref (J band 1.27 SNL-0, 1.46 SNL-1, 1.40 SNL-2), on the
  S15-based rows.
- V7 Kroupa/Chabrier conversion through Salpeter (Section 3).
- V8 SLACS radii from the I band (SLX1's beside band).
- Not varied, stated: external convergence (none published; a positive kappa_ext lowers the lensing mass and alpha_B);
  cosmology (all SNELLS papers WMAP7; S15 state Planck lowers alpha about 5%; SLACS keeps Auger's); external field
  (none; it would lower the law's addition and raise alpha_B); gas (none, as SLX1 primary); ellipticity.

## 7. Mutation twins (SNELLS side changed, SLACS side held at the primary value; separate lower-case outputs)

- twin_a (`snl1_twin_a.out/.json`): a0 x 100. Bite, one-sided: mean alpha_B <= 0.5 x its primary value, both footings.
- twin_b (`snl1_twin_b.out/.json`): Upsilon_ref halved. Bite: alpha_B(twin)/alpha_B(primary) >= 1.8 in every row and
  footing, and alpha_rep doubles within 1%.
- twin_c (`snl1_twin_c.out/.json`): M_ap halved. Bite: mean alpha_B <= 0.6 x its primary value, both footings.
- twin_d (`snl1_twin_d.out/.json`): word machinery. alpha_S replaced by mean alpha_B + 5 sigma_tot must give SCALES
  DIFFER; replaced by mean alpha_B must give ONE SCALE FITS BOTH SAMPLES; both footings.
A twin that does not bite voids the primary words of that footing.

## 8. Rules

Write only in this folder. No home paths, no chat quotes. Phase 2 outputs: `snl1.py`, `snl1.out`, `snl1.json`, the
twin files above. Commit explicit lane paths only.
