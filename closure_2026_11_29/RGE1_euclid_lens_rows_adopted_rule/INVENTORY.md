# RGE1 INVENTORY: what was read, and what the record already holds

2026-11-29. Lane RGE1 re-grades scorecard rows 39, 40 and 41 (the Euclid lens rows) with form B's adopted rule 6
(the law unscaled inside the third caustic R_3, XJ1's exact junction outside). This file is written before the
frozen criteria and before any script or number of this lane. Footings canonical / alt, never pooled. Cold dark
energy is a gravitating field component, never a particle. Kappa = 1/2 and the share 5.41 are FITTED.

## 1. Read, in this order

- `closure_2026_11_29/OWNER_DECISION_2026-11-29_RULE_6_THIRD_CAUSTIC.md` (rule 6 with k = 3; XJ1's exact junction; a
  system faster than v*(z) keeps the reference layout at every radius).
- `closure_2026_11_29/FORM6_form_b_six_rules_adopted/FORM_B_SIX_RULES.md`.
- `closure_2026_11_29/RSC1_rule_six_row_census/RESULT.md`, `rsc1_census.py`, the rows 39 to 41 of `rsc1_census.out`.
  Not read: its FROZEN_CRITERIA.md beyond what RESULT.md quotes (the script was read in full instead).
- `closure_2026_11_13/CJ1_candidate_completion/SCORECARD.md`: rows 39, 40, 41 and their notes only (read-only).
- `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py` (the prefix with `profile_E`, read in
  full) and `closure_2026_11_10/SRH1_settled_radius_history/srh1_lens.py` lines 1 to 100 (`halo`, `Mph`, `dMph`,
  `profile`, `dsig_prof`).
- `closure_2026_11_12/EUC1_eclipse_saturation_ceiling/euc1.py` (in full).
- `closure_2026_11_13/EUC17_mask_aperture_mass_reread/euc17.py` (in full) and RESULT.md.
- `closure_2026_11_14/EUC18_mask_mass_population_gate_reread/euc18_run.py` (in full), RESULT.md, `euc18.out` lines 1 to
  30, `euc18_collect.py` lines 112 to 195, the key list and gate block of `runs/primary/euc13_results.json`.
- `closure_2026_11_14/EUC20_mask_mass_grade_b_reread/euc20_bins.py` lines 1 to 80, RESULT.md lines 1 to 60.
- `closure_2026_11_14/EUC21_mask_mass_gas_lane_reread/euc21_run.py` and RESULT.md lines 1 to 60.
- `closure_2026_11_13/LNJ1_joint_switch_on_euclid_lenses/RESULT.md` (in full), `lnj1.py` lines 1 to 60, the header of
  `lnj1_per_lens.csv`.
- `closure_2026_11_12/EUC4_wide_lenses/euc4.py` lines 20 to 40 (word rule), the `Lens2` class of `EUC8`'s `euc8.py`,
  grep lines of `euc13.py`, `euc16.py` (lines 280 to 310, the reading that produced R3's boosts), `esz1.py`,
  `exr1.py`, `exr2.py` for how each builds its engine.
- Not read: ESZ1, EXR1, EXR2, EUC8, EUC16 result files beyond what the scorecard and EUC21 quote; WLG1; SQM1.

## 2. How each lane computed the form's mass inside the Einstein radius (from the code)

- **EUC1 (and every lane that imports it: EUC4, EUC13, EUC16, EUC17, EUC18, EUC20's bins).** `Engine.M2D`: the
  projected mass inside R_E of a spherical body, `M2D = (R_E^2 / G) * integral g(r) dr / sqrt(r^2 - R_E^2)` on 400
  Gauss-Legendre nodes in u = acosh(r / R_E), out to **r_max = 10^6 kpc** (an infinite body for this purpose).
  g = law S (`g^2 / (a0 + g) = g_N`) of the Newtonian field of the stars, which are an **extended** deprojected Sersic
  (Prugniel-Simien) body of total mass B x M_star, B = 10^b. The law's cold mass is **not capped** at the share and
  not cut at the turnaround radius. b solves M2D(B) = pi R_E^2 Sigma_cr(z_l, z_s) by 48 bisections in [-3, 3].
  Alt footing in these lanes: a0 = 1.132e-10 (not 1.1312e-10).
- **EUC17 / EUC18 / EUC20 / EUC21 (in-mask mass).** The catalogue mass is the model's mass inside the modelling
  circle; the body's total is M_cat / f with f = M2D_frac(mask radius, R_e, n). EUC17 and EUC20's bins add log10 f
  to boosts solved on the catalogue mass (the shift identity, their check K2). EUC18 and EUC21 rerun the source
  scripts with lm - log10 f. In both routes the physical mass the solve needs, 10^b x M_cat, is the same.
- **R3 (EUC16's 11 certified source redshifts).** EUC16's `reading` builds the lenses at their photo-z and catalogue
  mass and solves with the certified z_s; EUC17 reads the committed per-lens boosts from `euc16_sources.csv` and adds
  log10 f. It does not recompute them.
- **EUC18's wide-lens shortfall.** `share()` in `euc18_collect.py`: law S at B = 1 through `E.build` and `eng.M2D`,
  source at infinity, `share = (M_min - M2D) / M_min` where positive, on the 316 lenses with theta_E >= 1.7".
- **EUC8's `Lens2`, EUC4's `GasEngine` (ESZ1, EXR1, EXR2, EUC21).** Their own engines on EUC1's nodes: stars plus one
  extra component (r^-2 family, or a cored gas body) under law S, to 10^6 kpc. Not through `E.build`.
- **LNJ1.** EUC1's formula re-coded; below v*(z) the law on the stars, above it stars plus FRZ1's reference halo at
  X = 5.41, Newtonian, in a cylinder inside R_E. Membership by JNT2's model rule on the stars (EUC12's common scale,
  +0.036 dex). At the in-mask mass (EUC20's run): 108 / 22 lenses above v*.
- **RSC1 (the lead's census).** Point baryons, the law capped at the share (`min(Mph, X)`), both layouts integrated to
  the turnaround radius; the ratio is total projected mass (1 + cold) of the adopted layout over the capped law's,
  at the catalogue mass on EUC12's common scale, every lens treated as slow. Its "median" is the median of the
  absolute change.

So the lanes' convention and RSC1's differ in three places: extended against point baryons (immaterial beyond R_3,
which is far outside the stars), the law uncapped and to 10^6 kpc against capped and to r_ta, and the fast lenses.

## 3. What the record already holds on this question

- RSC1: classes N (canonical), L* (alt), FRAGILE on both, for rows 39 to 41; a post hoc bound that a gate graded on
  a median boost can move by at most 0.022 dex, so EUC17's corrected gate (+0.192 / +0.174) stays between its lines.
  A bound, not a re-grade.
- XJ1 graded the third-caustic layout on KiDS (G4), not on Euclid. No lane has run any Euclid gate with the adopted
  layout.
- The rows' committed current readings (scorecard rows 39 to 41 and the lane files): EUC17 R1 f25 0.060 [0.052,
  0.068] / 0.050 [0.043, 0.058] CEILING HOLDS (hit, not a pass); R2 f25 0.444 [0.355, 0.524] / 0.379 [0.298, 0.460]
  WIDE LENSES BREAK THE CEILING; R3 b_med +0.192 [+0.079, +0.338] / +0.174 [+0.061, +0.322] NO VERDICT; EUC18 Q1 NO
  VERDICT / NO VERDICT, Q2 CEILING BROKEN / CEILING BROKEN (FRAGILE on alt), lowest lower bound 0.283 / 0.256, W
  share 0.294 / 0.258; EUC20 G1 1.3 to 1.7" NO VERDICT / NO VERDICT (0.182 / 0.154), G3 LNJ1 NO SWITCH, FRAGILE on
  both; EUC21 Y1 ONLY A CUSP IS LEFT on both, B30 12.1 / 10.0 sigma, B100 64.2 / 53.3 sigma.

## 4. What I had seen of the adopted layout before the criteria

One exploration run (scratch, not in this folder): XJ1's prefix executed; `A0` 9.3603e-11 / 1.1312e-10, X (in units
of M_b) 59.49 / 59.50; one call of `halo` and `profile_E` costs about 0.36 ms; the shell series cover z 0 to 10; for
log M_b 11.3 on canonical, R_3 is 143, 102, 77, 59, 46, 36 kpc at z 0, 0.5, 1, 1.5, 2, 2.5 and r_ta reaches
x_ta = 112 to 40 r_M (r_M 17.2 kpc). No gate, boost or projected mass of this lane was computed.
