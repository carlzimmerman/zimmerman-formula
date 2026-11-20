# KXR1 amendments

## A1 (2026-11-19, after the first run of `kxr1_internal.py`, before the re-measurement and before test 1)
Disclosure: the first run printed every test-2 number together with KA1, so this amendment is NOT before the test-2
comparison. It changes a definition only, and both forms are reported.

KA1 failed on the level: the frozen stack d_j = sum W B (D - L) / sum W B (RT20's form; B cancels within a bin) gives
d6 45.48, d7 39.17 at h 0.672 (RT20's disclosed 39.2), while the record's 43.2 / 37.4 (OCS1 K1, M3A1's A x template) is the
boost-applied form d_j = B_j sum W (D - L) / sum W = 0.9496 x 45.48 = 43.19 and 0.9535 x 39.17 = 37.35. The bin-6 form-B
known answer 35.9 is the record's rounded 43.2 x 1.23 / 1.48; with unrounded inputs it is 43.19 x 1.2254 / 1.4840 = 35.66.

Amended KA1 and headline: d_j in the boost-applied form (the record's graded one). Bin-6 KA compares p6 with
d6 x pred/A (unrounded) and the record's 35.9 within 1 %. The slope moves by +0.011 between the two forms
(log(B7 / B6) / ln(RC7 / RC6)); errors scale by B_j. The first-run numbers (RT20's form) are kept in
`kxr1_internal_run1_rt20form.out` and reported; no word may differ between the two forms without being reported.

## A2 (2026-11-19, after viewing the rendered figures of arXiv 2402.08456 and before extracting any number from them)
What the paper shows (looked at, not read numerically): (a) Fig. "goodness_of_fit_KIDSalone": stacked tangential REDUCED
shear g_t of all eRASS1 clusters in KiDS-1000 against angle (arcmin), per KiDS tomographic bin 3-5 and cluster z bin
(0.1-0.3, 0.3-0.5, 0.5-0.8), 7 points each, radial range 0.5-2.5 Mpc, with the team's model band; (b) Figs.
"comp_KiDS_HSC_means" / "comp_KiDS_DES_means": the mean relative difference (DS_HSC - DS_KiDS) / DS_HSC (and DES) on the
SAME clusters against R in Mpc/h, per KiDS tomographic bin, 6 points 0.67-2.33 Mpc/h. No mass-split profile is shown.
The sample is all eRASS1 clusters in KiDS, not M3: the comparable mass range is not available.
Rules added before extraction:
- Graded test 1 (as frozen): g_t slope from the two points nearest 1.7 and 2.5 Mpc (angles converted at the bin's mean
  z: 0.20 and 0.40, h 0.672 distances of F1's table), per tomographic bin, then inverse-variance combined over tomographic
  bins within each z bin and over the two z bins. Compared with s_d and s_B as frozen. Because the sample is not M3, the
  like-for-like comparison is ALSO made against the record's own stack of the SAME clusters (the record's pipeline on all
  326, split by z 0.1-0.3 / 0.3-0.5, the same two radii): AGREES / DISAGREES with the record's own slope at that sample
  uses the frozen 1.5 / 2 sigma lines (difference Z).
- Reported, not graded: a power-law fit of the team's g_t points beyond 1.4 Mpc (per panel, combined), and the
  survey-difference figures: mean of (HSC - KiDS) / HSC and (DES - KiDS) / DES over the points at R >= 1.6 Mpc/h,
  inverse-variance over tomographic bins. A KiDS-only outer excess on common clusters would make these negative.
- Digitisation: vector paths only (PyMuPDF), axes calibrated on tick labels; markers / error bars from the drawing list.

## A3 (2026-11-19, after extraction, before any slope or difference was computed from the extracted points)
The extracted g_t angles are linearly spaced within each panel (z 0.1-0.3: 5.72, 7.35, ..., 15.62 arcmin, steps 1.63-1.69),
and theta / R is constant (to under 1 %) if the 7 points are the paper's stated linear 0.25 Mpc bins with centres
0.875, 1.125, ..., 2.375 Mpc (the innermost 0.5-0.75 bin is not drawn). A2's conversion at a fixed z 0.20 would place the
z 0.1-0.3 points at 1.15-3.1 Mpc, which contradicts the paper's stated 0.5-2.5 Mpc range. Amended: points are identified
with the paper's bins; graded slope between R 1.625 (nearest 1.7) and 2.375 Mpc (nearest 2.5), using the drawn angle
ratio (slope in theta = slope in R at fixed lens z). A2's literal choice is reported as a bracket. The z 0.5-0.8 panel is
reported only (outside the record's z <= 0.5). In the survey-difference figures, the one segment per colour at
R 2.087 Mpc/h with half-length 0.068 is the legend glyph (upper right box) and is dropped.
