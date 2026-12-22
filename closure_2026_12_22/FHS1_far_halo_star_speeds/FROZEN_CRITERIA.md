# FHS1 FROZEN CRITERIA: do the halo stars beyond 80 kpc move as fast as form B says?

Written 2026-12-22, committed alone, before any speed of any star beyond 80 kpc in the three star lists or in the
Gaia DR4 list was read, and before any script of this lane exists in the repository. Counting scripts were run first;
they read positions, magnitudes, distances, scores and the SIZES of the proper-motion errors, never a radial
velocity, a proper motion or a parallax. TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word (G12 is
settled by published DR4 measurements alone). kappa = 1/2, 5.41 and L* are FITTED. The two footings, canonical
(a0 = 9.36e-11) and alt (1.13e-10 m/s^2), are never pooled and never chosen by outcome.

## 1. Question

RAW1 tested form B on halo stars at 20 to 80 kpc. Nothing on record tests star speeds farther out. Beyond 80 kpc form B
has the Milky Way's circular speed almost flat. Do the stars there move as fast as that pull requires?

The spherical balance (Jeans) equation needs three things: how fast the stars move toward and away from the centre
(sigma_r), how fast they move sideways (sigma_t, per component), and how steeply their numbers thin out (n ~ r^-alpha).
For a flat curve it reads, to good accuracy, V_c^2 = (alpha - 2) sigma_r^2 + 2 sigma_t^2. Published work beyond 80 kpc
has sigma_r but only poor and contradictory sigma_t. New here: Gaia DR4 proper motions of confirmed RR Lyrae stars.

## 2. Known before freezing (disclosed)

**Form B (theory only, computed first, no data).** Census baryons, no external field inside 300 kpc (Carl's decision of
2026-11-12), Rule 6 outside the third caustic (R_3 = 99.5 / 99.4 kpc, XJ1's exact junction). Circular speed, canonical /
alt: 80 kpc 174.9 / 182.9; 90 kpc 174.4 / 182.3; 100 kpc 174.0 / 181.9; 120 kpc 175.6 / 181.9; 150 kpc 175.4 / 180.1;
200 kpc 172.3 / 175.5 km/s. DESI's published halo (M200 1.19e12, c 12; comparator H) at 80 / 90 / 100 / 120 / 150 kpc:
182.7 / 180.0 / 177.4 / 172.3 / 165.3. Baryons alone with Newton (comparator N): 56 at 90 kpc. **So this test cannot
separate form B from an ordinary heavy halo.** It can only ask whether form B's own pull is right.
Predicted (sigma_r, sigma_t) at 90 kpc for alpha = 4.4, canonical: beta -0.5: 75, 92; 0: 83, 83; 0.3: 89, 75; 0.5: 94, 67;
0.8: 104, 46 km/s (alt about 4 per cent higher).

**Published speeds beyond 80 kpc, all read before freezing.** DESI DR2 K giants (arXiv:2604.01628, Table 1, 80 to 160 kpc,
164 stars): sigma_r 101.4 +6.6 -5.5, sigma_phi 84.3 +9.1 -10.6, sigma_theta 84.8 +9.0 -10.6, beta 0.305; the same paper's
Table 3 prints sigma_r of 144 to 149 with errors of 1 for the same radii, which cannot be reconciled with its Table 1 and
is not used. H3+SEGUE+MagE giants (arXiv:2406.01676, 851 stars beyond 40 kpc): sigma_r 106 +- 4 at 40 kpc, 77 +5 -4 at
100, 69 +6 -5 at 120; sideways 28 +5 -4 and 38 +- 4 at 100. The same stars binned in arXiv:2612.27403: radial 60 +- 5 to
85 +- 19 at 80 kpc, 60 +- 8 and 51 +- 10 at 105 to 108; sideways 56 and 57 +- 5 at 109. Keck RR Lyrae (arXiv:2512.09795, 55
stars, 60 to 160 kpc): 70.0 +- 7.0. PTF/Keck RR Lyrae (arXiv:1710.01276, one of the three lists used here): beyond 85 kpc
90 km/s with all 26 stars, 65 without 3 outliers. Older: 50 to 60 at 100 to 150 kpc (arXiv:1205.6203). DESI halo stars at
88.8 kpc as binned in 2612.27403: north 56.5 +- 6.4, south 79.9 +- 35. One single speed of the PTF list (-240.2 km/s) was
seen in passing in a text search.
**Star counts.** RR Lyrae: 4.47 +0.11 -0.18 to 145 kpc (arXiv:2402.14055), 4.09 +- 0.10 to 300, 5.42 +- 0.14 to 100, 4.40,
4.17, 4.0; this repository's own (RRL1, RRL3R): 3.93 in PS1 beyond 39 kpc, 4.90 in the Dark Energy Survey. K giants 5.20 +- 0.14
beyond 76 kpc (arXiv:2512.01350), in one northern region 3.56 out to 103 kpc and 7.5 beyond. BHB 4.71 at 50 to 80 kpc, others
2.9 to 3.2 to 160 to 220 kpc.
**Drift.** RFX1 already grades the Magellanic Cloud's tug on the Milky Way; newest published value 44.0 +- 5.4 km/s at 80 to 120 kpc.
**Counts of this lane's own samples after all cuts:** 28 BHB, 10 K giants, 39 RR Lyrae with radial velocities at 80 to 140 kpc;
174 confirmed RR Lyrae with DR4 proper motions at 80 to 120 kpc (148 PS1, 26 DES; 84 north), median error 102 km/s per component.
**Expectation, stated so that it can be checked:** the published radial speeds (60 to 77 against 101) suggest f between 0.8
and 1.1, more likely below 1 than above. If sigma_r is near 75, f = 1 needs sideways speeds near 90 km/s. The sideways speeds
are the unseen number that decides.

## 3. Data

- `BHB`: DESI DR1 MWS BHB v1.0 (MWS_BHB.fits, sha256 5669c821...5246), RAW1's columns; DR4 proper motions from
  `ocr1_xm.csv` (OCR1B: exactly one probable DR3 match, ids read as exact integers, ruwe < 1.4).
- `KG`: SEGUE K giants, Xue et al. 2014 (VizieR J/ApJ/784/170/table4: RAJ2000, DEJ2000, HRV, e_HRV, Dist).
- `RL`: PTF RR Lyrae with Keck spectra, Cohen et al. 2017 (VizieR J/ApJ/849/150: Dist, RV-GSR, e_RV-GSR; rows flagged Sgr = a removed).
  Speeds are already in the Galactic frame; the paper does not print its solar motion (variant v13).
- `PM`: Gaia DR4 `vari_rrlyrae` RRab with |b| > 20 deg (OCR1's file `ocr1_rrl_dr4.csv`), kept only if within 1 arcsec of a PS1 RRab with
  score S3ab > 0.9 (Sesar et al. 2017) or, failing that, a DES RRab with RF3 > 0.9 (Stringer et al. 2021), whose distance
  modulus is used. ruwe < 1.4, finite proper motions, errors and correlation. Two independent classifiers must agree.

## 4. Frame and cuts

R0 = 8.122 kpc, z_sun = 20.8 pc, solar velocity (12.9, 245.6, 7.78) km/s (RAW1). x from the Sun to the centre, y along
rotation, z north. 4.74047 km/s per mas/yr per kpc. Window 80 <= r < 120 kpc. Sagittarius band |B_Sgr| < 15 deg removed (RAW1's
formula). |v_gsr| <= 400 km/s for radial velocities. Removed: circles (RA, Dec, radius in deg) LMC 80.89 -69.76 15; SMC 13.19 -72.83 8;
Fornax 40.00 -34.45 3; Sculptor 15.04 -33.71 3; Draco 260.06 57.92 3; Ursa Minor 227.29 67.22 3; Sextans 153.26 -1.61 3; Carina
100.40 -50.97 3; Leo I 152.12 12.31 3; Leo II 168.37 22.15 3; Bootes I 210.03 14.50 3; Crater II 177.31 -18.41 3; NGC 2419 114.54
38.88 1; Ursa Major I 158.72 51.92 2; Pal 3 151.38 0.07 1; Pal 4 172.32 28.97 1; Pal 14 242.75 14.96 1; Eridanus 66.19 -21.19 1; Hercules
247.76 12.79 1; AM 1 58.76 -49.62 1. The same star in two radial-velocity lists (within 2 arcsec) counts once (BHB, then KG, then RL).
A star may be in both `RL` and `PM`: its two entries use different velocity components and are treated as independent.

## 5. Model and fit

Each star's velocity: mean = U (constant vector: the drift) + v_r0 outward + v_phi around z; spread = f^2 sigma_r^2(r) [(1 - beta) I + beta r^ r^T],
where sigma_r^2(r) = (1 / (n r^(2 beta))) Integral_r^inf n s^(2 beta) g(s) ds, n = r^-alpha, g = the model's pull. f is the ratio of the
stars' speeds to the speeds the model requires; f^2 is the ratio of the pulls; f x V_c(90 kpc) is the measured circular speed.
Radial velocities: Gaussian with their errors. Proper motions: two components, errors with their correlation times a scale chi, plus
a 5 per cent distance error on the observed tangential velocity. BHB: all three components together where DR4 has them.
Contamination of `PM` only: a fraction eps_q of objects with zero true proper motion (quasars) and a fraction eps_b with a 400 km/s
spread; both free in [0, 0.15].
**Error scale chi** is measured first, on RR Lyrae inside satellites (same class, same magnitudes, same matching): within 0.75 deg of
Draco, Sculptor, Ursa Minor, Sextans, 0.1 deg of NGC 2419, distance modulus within 0.35 mag of the group's median; own mean motion per
system, 10 km/s internal spread, iterated 4-sigma clip. In the fit chi has a Gaussian prior at that value with its error and 0.03 in
quadrature. If chi is outside [0.9, 1.3]: NO VERDICT.
Free: f, beta in [-4, 0.95], U (3), v_r0, v_phi, chi, eps_q, eps_b. Maximum likelihood; sigma_stat = half width where the
profile likelihood of f falls by 0.5. alpha = 4.4 +- 0.5 for every kind of star (the two own RR Lyrae values 3.93 and 4.90 are its ends, and
the published RR Lyrae and giant slopes scatter by about that much); sigma_alpha = half of f(4.9) - f(3.9) in size.
**Bias:** 200 mock catalogues at the real positions with the real errors (f = 1, beta = 0.3, U = (0, -17, -31), v_r0 = -20, v_phi = -10, chi = 1.05,
eps_q = eps_b = 0.01, canonical field). f is divided by the mocks' mean f if that mean is within 5 per cent of 1; otherwise NO VERDICT.
sigma_stat is replaced by the mocks' scatter where that is larger. sigma_f^2 = sigma_stat^2 + sigma_alpha^2.

## 6. Words (each footing separately), z = (f - 1) / sigma_f

- **PASSES**: |z| <= 2.
- **LEANS COLD** (stars slower than form B needs) or **LEANS HOT**: 2 < |z| <= 3.
- **FAILS COLD** or **FAILS HOT**: |z| > 3.
- **NO VERDICT**: sigma_f > 0.15, or a known answer below fails, or a stop rule above.
- **FRAGILE** is added if any variant changes the word: v1 chi = 1; v2 no contamination parts; v3 radial velocities clipped at 3 sigma; v4
  Sagittarius band 20 deg; v5 the law at every radius (no Rule 6); v6 star counts steepening to r^-7.5 beyond 103 kpc; v7 without the BHB; v8
  without the K giants; v9 without the RR Lyrae radial velocities; v10 window 80 to 100 kpc; v11 PS1 stars only in `PM`; v12a, v12b distances of `PM`
  times 1.05, 0.95; v13 RR Lyrae radial velocities shifted by a 20 km/s change of the solar rotation speed.
  Variants keep the nominal bias factor and sigma_f.
- **CONTESTED** is added, naming the sample, if the word changes when the radial velocities of this lane are replaced by one published
  sigma_r: K giants 101.4 +- 6.1 at 92 kpc, H3+ giants 77 +- 4.5 at 100 kpc, Keck RR Lyrae 70.0 +- 7.0 at 100 kpc. The known numbers can only weaken
  the word of the unseen ones, never strengthen it. Also printed: all four samples together, with their own scatter added.
- Comparators H and N get the same z, printed, not graded.

## 7. Known answers and power (before the stars are opened)

K1 the integral against the closed form for a power law (0.1 per cent). K2 the field against the numbers of section 2 (0.3 per cent) and RAW1's masses at
80 kpc, 5.691 / 6.218e11. K3 RAW1's own BHB stars at 55 to 80 kpc through this lane's loader: 125 stars, 95.3 +- 0.5 km/s. K4 the mocks: mean f within
5 per cent of 1, and the 68 per cent interval holds the truth in 55 to 80 per cent of them. Power: 100 mocks each with f = 0.75, 0.85, 1.15, 1.25: how often
the word leaves PASSES. It is stated in the result whatever it is.
Mutations after the run (each must move f or fail a check): M1 the Sun's motion with its sign flipped in the proper motions; M2 the two proper-motion
components swapped; M3 sigma_t forced to zero (what radial speeds alone would have said).

## 8. Also printed, no word

The same recipe at 60 to 80 kpc (a bridge to RAW1). sigma_r and sigma_t themselves. The enclosed mass. The drift U and its part along RFX1's
direction (l, b) = (74.4, -51.0), read against RFX1's bounds by RFX1's own rule (z = (v - B) / error, EXCEEDS at 2): information, RFX1 is not re-graded.

## 9. Order

Criteria alone (this commit); scripts, known answers, satellites and mocks; then the stars, once; mutations; then a blind repeat by an agent that gets
this file and the data but no number of the run. A disagreement is reported. Departures go into DEPARTURES.md, dated. Limits named now: spherical
balance, one beta over 80 to 120 kpc, a halo that is being stirred by the Magellanic Cloud, one slope for three kinds of star.
