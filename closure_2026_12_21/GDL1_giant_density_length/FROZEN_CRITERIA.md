# GDL1 FROZEN CRITERIA: how fast do the giants thin out beyond 12 kpc?

2026-12-21. Committed before any density, scale length or velocity of this lane. Information only; no gate word moves; adopts nothing. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt never pooled. Rule 6 stays ADOPTED.

## 0. Known before this file (not blind)
- CEH1 (origin 1627277102): within 30 degrees of azimuth at 12-18 kpc the Cepheids run 10.0 +- 3.2 km/s above giants in the same patches (post hoc). MWD1 and CEH1 ASSUME h_nu = 3 kpc in the
  giants' drift correction. CEH1's scan: the gap is +6.1 at 2 kpc, +2.2 at 1.5, about 0 at 1.3. So the h_nu that favours either outcome is known.
- Published (read before this file): Lian+2022 (arXiv:2204.10327, Table 1), APOGEE, low alpha, outer scale length 4.2 kpc at [Fe/H] -0.6, 2.0 to 2.5 at -0.4, 1.6 to 1.7 at -0.2, 1.1 to 1.5 at 0. Expectation: shorter than 3.
- Seen while designing, no density or radius profile: 99 to 97 % of DR4 giants with RP < 14.5 have a radial velocity (`gdl1_fetch.py`, counts only); the Zhang quality cut keeps 42 to 70 % depending on
  brightness and latitude; parallax S/N >= 5 holds for 97 % or more at RP < 14.5.

## 1. Tracer and data
MWD1's cross-match (sha256 prefix 4318dcaae1864c8e), no new star fetch. Frame: OCR1's (R0 8.122 kpc, z 20.8 pc). Distance 1/w (Zhang). M = RP + 5 log10(w/100) - k E, k = 1.6.
Tracer: BP-RP >= 1, DR4 logg < 3 (as fetched), Zhang quality < 8, w/err >= 5, [Fe/H] >= -0.6, M in [-2.5, -1.5] (outer zone) or [-1.5, -0.5] (inner zone, information).
Zones: OUT R 12-18 kpc, azimuth within 30 degrees. INNER R 9-12, within 20 degrees.

## 2. Selection
- Weight 1 / (c_match c_quality c_RV). c_match: share of DR4 giants with a Zhang match, by RP, latitude, longitude. c_quality: share with quality < 8, by RP, BP-RP, latitude. c_RV: `gdl1_fetch.py` table.
- **Complete cells only.** 1 x 1 degree pixels; E50 and E84 from giants in the pixel (beyond 4 kpc: all stars at d >= 4 kpc, at least 10). A cell (pixel, distance) counts if M_faint + 5 log10(100 d) + k E84 <= 14.5
  and the bright end is fainter than RP 9. Stars and volume are both dropped elsewhere. Volume by Monte Carlo points over the same cells, latitude within 15 degrees.
- Density = weighted stars / complete volume, in R bins of 1 kpc (OUT) or 0.5 (INNER) and slabs of height 0-0.25, 0.25-0.5, 0.5-1, 1-1.5, 1.5-2 kpc.

## 3. Scale length
- Slab slope: straight line in ln(density) against R, weights from Poisson and a 5 % floor; bins need >= 20 stars. Combined 1/h = mean of slab slopes weighted by the star numbers of CEH1's kinematic sample per slab
  (that is the average the Jeans equation takes).
- **Calibration by mocks.** Discs of known h (1.25, 1.5, 2, 2.5, 3, 4, 6 kpc), flaring, with the observed luminosity function, pixel dust, and each star's parallax error drawn from real stars of similar RP and M,
  through the same code. The reported h is the input h whose recovered value equals the measured one.
- Statistical error: jackknife over 6 azimuth sectors x 2 hemispheres. Systematic: the largest single shift in 1/h among: M half-slices; limit RP 14.0; no quality cut; logg <= 2.2; distances x 0.94;
  k 1.4 and 1.8; S/N >= 8; azimuth within 20 degrees; parallax errors x 1.2 in the mocks. Errors added in quadrature in 1/h.
- Information: h over 12-15 and 15-18 kpc, per slab, and INNER.

## 4. Consequences
- **V1.** CEH1's wedge gap G (22 cells, its code) and the giants' curve with the measured h_nu. Systematics: h_nu +- 1 error, distances x 0.94, tilt term off, local sigma_R slope of 12-18 kpc. Cepheids keep h_nu = 3
  (their drift is under 1 km/s).
- **V2, an internal test without Cepheids.** Four [Fe/H] groups (-0.6, -0.4, -0.2, 0, +0.4) of giants, each with its own measured h and its own moments, must give one V_c in OUT.
- **V3.** CEH1's FORM B LOW rule with the new giants: both tracers above the top of the s band (+10.5 % baryons) by >= 2 sigma in OUT.

## 5. Words
- **H-word:** 3 KPC TOO LONG if h + 2 sigma < 3; 3 KPC TOO SHORT if h - 2 sigma > 3; 3 KPC FITS if h is within 2 sigma of 3 and sigma <= 0.5; else UNDECIDED. (sigma taken on the side facing 3.)
- **GAP:** CLOSED if abs(G) < 5 km/s and < 2 sigma; OPEN if G >= 5 and >= 3 sigma; REVERSED if G <= -5 and >= 3 sigma; else PARTLY.
- **V2 gate:** passes if the largest difference between groups is <= 6 km/s or the four agree at p > 0.01. If it fails, GAP and FORM B LOW are quoted as information only and the lane says the drift correction is not trusted.
- **FORM B LOW** per footing as in V3. If only one tracer is above, say which.
- A short h_nu would count against form B canonical in the outer Milky Way; a long one in its favour. Both are reported the same way.

## 6. Checks
KA1: mocks at h = 1.5 and 3 with new seeds return the input within 10 % after calibration. KA2: with h_nu = 3 the V1 code returns CEH1's G = +10.02 and giants' curve to 0.01 km/s. KA3: a mock with constant density returns
abs(1/h) < 0.03 per kpc. M1: dropping the complete-cell rule must move a mock's h by more than 15 %. M2: distances x 1.15 must raise h. M3: weights set to 1 on mocks made with the quality loss must move h by > 2 %, else the
weights are reported as irrelevant. Lean: the word rules on the read values; a false twin must fail.
