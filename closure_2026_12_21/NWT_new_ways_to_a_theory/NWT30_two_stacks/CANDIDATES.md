# NWT30 CANDIDATES (written after the record check, before any stack, pair count or comparison of this lane)

Information only; adopts nothing; G11a stays FAILS; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## 0. What the record check found (nothing below is this lane's result)

- **FN4c** (`finish_2026_11_04/FN4_galaxy_rows_data/FN4c_brouwer_lens_rebuild`) rebuilt the published lens list from the authors' public code: 255,052 lenses against 259,383, where
  the record's list W10 has 181,477. Rules that differ from W10: separation in three dimensions with angular-diameter distances, masked neighbours counted, a flux scale that
  depends on magnitude (W10: +0.15 dex for all), masses +0.056 dex, Omega_m 0.2793. It changed only a lens inventory; **no shear was ever stacked on that list.**
- **GPC1**: the raw stack with rotated ellipticities scatters like the published errors to 1 per cent; the jackknife errors are 1.4 to 1.6 times wider at every radius. GPC1 put this
  down to scatter between haloes. RAW11 subtracts ONE random point per lens, with the lenses' own weight, and divides by the same randoms for the boost. That alone doubles the
  shape noise (factor 1.41). No lane found says so. Tested first here.
- The published files carry their own counts: `wk2` = sum of w k^2 and `w2k2`; the printed error equals sqrt(w2k2)/wk2 exactly (seen during the record check, from the published files
  alone, together with the lens counts of W10 per bin: 50,822 / 41,748 / 43,721 / 45,140). So their effective number of pairs can be compared with ours directly.
- The published files also carry the CROSS shear, which has no signal. Its point-by-point correlation with our cross shear MEASURES how much noise the two stacks share, and tells
  which lens list and estimator is nearest to theirs without looking at the signal or at any theory. This is the lane's fingerprint.

PROVISIONAL (read on web pages: arXiv 2106.11677; the authors' public configuration files `ggl_mdm_k1000.config`, `ggl_k1000_replace.config`, `run_shearcode.py`,
`create_weightcat.py`; arXiv 2007.15633 Table 1): Omega_m 0.2793, h 0.7; proper distances; inverse critical density integrated over a source n(z) made by direct calibration (the file
named is the KiDS-450 calibration sample), not over the SOM n(z), over z_s > z_l, and over a lens photo-z width 0.02; sources 0.1 < z_B < 1.2, z_B > z_l + 0.2; mean multiplicative
bias 1 + mu = 0.985 (in the files); about 5 million randoms; masses `logmstar_GL` (+0.056 dex) in the bins; lens weights None or the stellar mass, per run; lens-fit weights and
ellipticities of a DR4.1 file that need not have the SOM-gold cut. m per tomographic bin -0.009, -0.011, -0.015, 0.002, 0.007. The pipeline itself (kids_ggl) was not found at the
addresses tried.

## 1. Estimators

Base = RAW11's central cell: W10, z_ANN, point Z_B, z_B > z_l + 0.2, proper, Omega_m 0.3, one random per lens subtracted, boost on, gold sources. One pass over the raw catalogue,
sums per (mass bin, patch, ring). Same 200 patches.

**Part A.** Per bin and ring: pairs, sum w k^2, sum w^2 k^2, the ellipticity scatter; shape-noise error with and without the term from the randoms; against the published error, the
published wk2, and RAW11's jackknife. Jackknife redone with randoms and boost off, with randoms on, and with 5 or more times more randoms.
Second word:
- REBUILT ERRORS TOO LARGE if the published error is within 15 per cent of the shape noise of its own wk2 and of our count for a list of its size, and the rebuilt jackknife falls to
  within 25 per cent of shape noise once the randoms' own noise is taken out;
- PUBLISHED ERRORS TOO SMALL if the jackknife without the randoms' noise stays above 1.25 times the published error (scaled to equal counts) in the median of the 48 graded points;
- BOTH FAIR if each is right for its own estimator and the difference is explained by lens and source counts.

**Part B**, one change at a time from Base, in the order of the frozen criteria, then combined:
1. Critical density: (1a) SOM n(z) of the source's tomographic bin; (1b) one n(z) per lens, the mix of the sources behind the cut; (1c) as 1a, shifted by the source's Z_B minus its
   bin's mean; (1d) 1b with the lens photo-z width 0.02(1+z); (1e) one n(z) of the whole source sample for every lens.
2. Multiplicative bias per tomographic bin (values above), and the published 0.985.
3. Source cut dz 0.1, 0.3; 0.1 < z_B < 1.2.
4. Conventions: Omega_m 0.2793; comoving R; comoving critical density; both.
5. Lens list: (5a) W10 with FN4c's masses; (5b) FN4c's list (255,052) with its masses +0.056; (5c) FN4c's V8 list; (5d) 5b with bins on masses without the +0.056; (5e) lenses in both
   lists. Lens counts and mean log M_gal per bin against the paper's 10.14, 10.57, 10.78, 10.96.
6. Ring edges: rings moved by a tenth of a ring width; mean radius.
7. Randoms: none; one per lens; many.
8. Boost off.
9. Pair weights: w k^2 (base); lens also weighted by M*; w alone.
10. Published-like P* = 5b + 1b (or 1a if nearer in fingerprint) + m + Omega_m 0.2793 + many randoms + no boost.

## 2. Test of agreement (fixed now)

- d = published / bias, X = our estimator, 48 points (R >= 0.08 Mpc), ring for ring.
- Noise of the difference: C_D = C_pub + L L' C_X - rho L (S_pub S_X' + S_X S_pub'), where C_X = our shape-noise errors from the pair sums (the randoms' own noise included when used)
  with the published correlation matrix, S = Cholesky factors, rho = the measured correlation of the two CROSS shears over the 48 points in units of their errors, held in [0, 0.98].
  Large-scale scatter is common to both stacks (same sky) and is left out: this makes the test stricter.
- Levels L_b by least squares with C_D, iterated; error from C_D. A level agrees if |L - 1| <= 0.05 or <= 2 sigma.
- Shape chi-square: levels free, 44 degrees of freedom, line p >= 0.01.
- Printed beside, no word: rho at its measured value plus and minus its error, rho = 0, and the jackknife form of C_X.
- One named change counts as the cause if the base with only that change agrees; "two together" likewise. If only a longer combination agrees, the word is CAUSE FOUND only when at most
  two of its members carry the agreement (dropping any other member keeps it); otherwise PARTLY.
- If Base already agrees under this test once the noise is counted properly, the cause is the noise of the rebuild, and that is the named change (random points).

Fairness: no model of form B, of the law or of a halo is loaded by any script of parts A and B. Part C runs only after `WORDS.md` is committed. "Best justified" for part C = the one
that agrees with the published convention where the paper states it and uses the calibrated n(z), chosen from parts A and B only.

Controls: K1 RAW11's stored sums and graded profile returned to 1e-6; K2 injected shear recovered within its error; K3 cross shear consistent with zero; K4 rotated ellipticities
scatter as counted. MUTATE: raw ellipticities times 1.2 before stacking; the levels must fall by 1.2 and the word must change; exit 1.

Expectation, before any number: the randoms explain the error ratio (80 per cent). Levels: the lens list and its masses are the likeliest cause of 0.80 and 0.86 (45 per cent), the
critical density second (30), noise alone third (15).
