# CIA1 amendment A1: checks on the post hoc candidate, fixed before any of them is run

2026-11-28, committed alone before `cia1_a1.py` exists. POST HOC, INFORMATIONAL. The governing result (CFG809: NOT DETECTED,
log M_gas < 11.20, NO SIDE 8 of 8) stands. kappa = 1/2 FITTED; one disc excludes no model; not theory closed.

## What happened

- **Run 1 is void for centre C1.** The script demanded that the cube and continuum boxes agree to 0.01 px; they are offset by
  0.035 px (0.7 mas), so it printed "grids differ: C1 = C0" and measured the catalogue position twice. That is an implementation
  fault against the criteria, which define C1 as the continuum peak found from the continuum image alone. Its outputs are kept as
  `cia1_run1_C1_fallback*`. Its C0 numbers are valid and read NO CANDIDATE (largest S/N +2.77, p_global 0.086).
- **Run 2** places C1 as the criteria say (0.371" from the catalogue position; continuum peak 88.6 uJy/beam, 7.0 times the
  image rms) and takes the two boxes as one grid when they agree within 0.1 px, which also forms mode E. Controls all pass; the
  MUTATE twin bites.
- **Run 2 reads:** primary cell (C1, 0.30", |v| <= 300) S/N +2.41, NOT DETECTED. Search: largest S/N +5.88 at C1, radius 0.20",
  |v| <= 100, v0 = 0 (S dv +0.2186, sigma 0.0372); none of 196 off-source positions reaches it (largest 4.14);
  p_global = 0.0051, the smallest value 196 positions can give: **STRONG CANDIDATE (post hoc)**.
- **Read after seeing that:** the published CO(6-5) line of this galaxy (Boogaard et al. 2020, table of line fits, in
  `data_assembly/gs4_24110_lit/b20/` since October): z = 1.9975 +- 0.0002, FWHM 248 +- 44 km/s, 1.09 +- 0.22 Jy km/s. The plan's
  +-300 km/s window came from CFG572; it is 2.4 times that FWHM. This is disclosed, not used to re-grade the search.

## Checks (candidate cell: mode P, C1, radius 0.20", |v| <= 100 km/s, v0 = 0)

- **A1-1 denser null.** Off-source lattice of step 19 px between 2.0" and 7.0" from C0 (neighbours overlap for the larger
  radii and are correlated; said, not corrected). Same 190 cells, same rule: p_global <= 0.01 keeps the label.
- **A1-2 mode E in the candidate cell** (continuum from the release continuum image instead of the 233-channel median).
  Information; E is the less noisy subtraction and here the more conservative one if it reads lower.
- **A1-3 spectrum scan.** Same aperture, mode E, |v - vc| <= 100 at vc = -1400, -1200, ..., 0, +200 km/s (nine windows that do
  not overlap; mode P is unfair to windows inside its own continuum sample). Noise per window from the denser lattice. Passes
  if the vc = 0 window is the largest and no other window has |S/N| >= 4.
- **A1-4 halves.** [-100, 0) and [0, +100] km/s, mode E: passes if both are positive and each has S/N >= 2.
- **A1-5 position.** In the mode P map of |v| <= 100, the flux-weighted centroid of the positive pixels within 0.30" of C1:
  passes if it lies within 0.10" of C1.
- **A1-6 literature-matched cell (one reading).** Centre C1, the pre-declared primary radius 0.30", |v| <= 124 km/s (half the
  published CO(6-5) FWHM on each side), modes P and E. Reported as what the primary cell reads when its window is taken from
  the published line instead of from CFG572. Not independent of the search (same pixels); no label.
- **Label.** "CANDIDATE SURVIVES A1" only if A1-1, A1-3, A1-4 and A1-5 all pass; otherwise "CANDIDATE WEAKENED" with the
  failing check named. Either way it stays a post hoc candidate and is not a detection under CFG809.

## A1-7 assumptions in the numbers (owner's ask, 2026-11-28)

Printed, with their size: (a) nothing in S dv, sigma, S/N or p_global depends on a cosmological background or on any model;
(b) gas and stellar masses scale as D_L squared and kiloparsecs as D_A, so g_bar is unchanged and g_obs scales as 1/D_A:
D_A and D_L at z = 1.9975 for the plan's flat LCDM (H0 70, Om 0.3), for flat LCDM (67.4, 0.315) and for the CPL background
CFG571 uses for its dark-energy-tracking branch (w0 -0.838, wa -0.62, Om 0.315, H0 67.4), and the shift each makes in log
M_gas, R_e and log g_obs; (c) the tracer assumptions of the plan (T_ex 25 K against 40 K; X_CI 1.9e-5 against 3.0e-5) as
shifts in log M_gas; (d) listed, not computed: the stellar mass comes from SED fits (two published values 0.13 dex apart, a
0.2 dex systematic in the plan), and V_c = 206 km/s at R_e comes from RC100's forward models of H-alpha kinematics, which
include a pressure-support correction and a parametrised halo; the governing plan takes both as published.

## Reading C (post hoc, "as if detected"; only if the candidate survives A1)

The candidate's flux as a CI21 detection through the governing wording rule: (i) the candidate-cell flux as measured; (ii) the
same divided by the fraction of a Gaussian line of FWHM 248 km/s inside |v| <= 100 (0.658). Shapes: the plan's R_g = R_d and
1.5 R_d, and the continuum size. Both footings, both stellar masses, four models. Labelled "post hoc, as if detected": the
governing score remains NO SIDE, and no model is described as supported or disfavoured.

## A1-8 the decisive follow-up (needs the owner's yes; not run here)

CO(7-6) (rest 806.652 GHz, observed 269.108 GHz) lies in the neighbouring window of the same release,
`member.uid___A001_X3845_X3a.Pointing-F_sci.spw29.cube.I.pbcor.fits` (7,018,934,400 bytes; not covered by the 2026-11-04
approval). Rule fixed now for when it is read: same centre C1, radius 0.20", |v| <= 100 km/s about CO(7-6), per-pixel median
continuum from that cube's channels more than 600 km/s from both lines, noise from the same off-source lattice. S/N >= 3:
"CONFIRMED BY A SECOND LINE". Otherwise "NOT CONFIRMED BY CO(7-6)", which does not say the candidate is false, because the
line ratio is not fixed in advance.
