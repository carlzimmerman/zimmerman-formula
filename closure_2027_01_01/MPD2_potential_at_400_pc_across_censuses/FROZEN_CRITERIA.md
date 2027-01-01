# MPD2 frozen criteria: does the measured potential at 400 pc above the plane at the Sun exclude ODF1's flattened cold shape on EVERY star-and-gas count, not only on each row's own?

2027-01-01. Committed alone, before any program of this lane is written and before any new model number of this lane
is computed. **INFORMATION ONLY.** The measurement is public and was seen by the project (MPD1); this lane moves no gate
word. G16 is graded only on blind data under G16-P; G12's density row is a separate registered row and is not touched.
kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled. Cold dark energy, never a particle.

## 0. Why this lane, and what was seen before this page (declared)

MPD1 (frozen 0597d36ca9, result 8c23f2d8f7) scored Widmark et al. 2021's potential at 400 pc (M9) on each ODF1 row's
own baryons only, as its page said, and found 20 to 35 sigma. Its departure D4 (POST_HOC) read the same numbers across
rows: the cold part alone adds 152 to 235 km^2/s^2 (canonical) and 175 to 266 (alt), while the measurement leaves at
most about 86 above the lightest baryon row. D4 mixed rows and was read after the numbers, so it could not turn a word.
This page sets the rule across star-and-gas counts first.

Seen before this page:
- All of MPD1's printed numbers (mpd1.out, RESULT.md): for each of ODF1's five rows and both footings, Phi400 of ODF1
  (420.8 to 512.4), of baryons alone (233.7 to 308.5), of the round reading and of the predicted halo (16 to 35 above
  baryons). So way A below (the additive reading) is largely predictable from numbers already printed. That is why way A
  is stated as a check of D4 made frozen, and why way S (new solves) is the part of this lane whose numbers are not known.
- Widmark et al. 2021 (A&A 653, A86; arXiv:2105.14030, the arXiv PDF as fetched 2027-01-01), read while writing this
  page: sec. 6, eqs. 29-31 and the paragraph after Fig. 6 (values in section 2 below).
- No census-matched solve (way S) has been run. Its numbers are not known to the writer.

## 1. The quantity

Phi400 = Phi(R0, 400 pc) - Phi(R0, 0) = integral from 0 to 0.4 kpc of -g_z(R0, z) dz, in km^2/s^2, R0 = 8.122 kpc, the
Sun in the plane, computed as in MPD1 (`phi400`, 801 points, on the solved field). This is what Widmark+2021 measure
(their Phi(z) relative to the plane at the Sun, with the Sun's height handled by their Z values, eqs. 29 and 31).
The cold part's own share: dPhi_cold(row) = Phi400[ODF1 on row] - Phi400[baryons alone on the same row].

## 2. Measurements (quoted, with places) and the baryon count of the measuring team

| id | what | value (km^2/s^2) | sigma | where |
|---|---|---|---|---|
| W-A | Widmark+2021, joint samples abs(s) <= 3, mean over Z = 0, 10, 20 pc | 301.8 | 6.0 (their statistical plus spread over Z) | sec. 6, eqs. 29-30 |
| W-B | Widmark+2021, the one sample cut to sqrt(X^2 + Y^2) < 300 pc | 312.9 | 11.2 | sec. 6, eq. 31 and text after it |

W-B is the higher and less precise value; it is scored beside W-A so that the choice of sample cannot make the tension.
The paper says its baryon model may carry systematic errors larger than its statistical ones (sec. 6 and 7); no number
is given for the potential, so none is invented here. W-A and W-B are one team; a tension needs both (section 4).

Baryon count of the measuring team (a census of its own, used in way A): **C-W: the baryons and the density correction
of their eq. 5 give 265.0 +- 16.0 km^2/s^2 to Phi(400 pc)** (sec. 6, the paragraph after Fig. 6).

## 3. The star-and-gas counts (censuses) and the two ways

Censuses (each alone, never averaged):
- C-own: each ODF1 row's own baryons (McMillan 2017 = primary; low, middle1, middle2, high = MWC1's bracket).
- C-McKee: McKee, Parravano & Hollenbach 2015 midplane baryons 0.084 Msun/pc^3 (gas 0.041 + stars with remnants and
  brown dwarfs 0.043).
- C-HF: Holmberg & Flynn 2000's visible disc, 0.095 Msun/pc^3.
- C-W (way A only): Widmark+2021's own baryon model, 265.0 +- 16.0 km^2/s^2 of Phi400.

**Way S (self-consistent; new solves).** The law makes the cold part from the baryons, so a lighter count must be solved,
not added. For each ODF1 row and each of C-McKee and C-HF, the row's baryon density is rescaled so that its midplane
value at (R0, 0) equals the census value, in two ways, and ODF1's solver (imported unchanged, eps = 0.003, grid f = 1)
is run on the rescaled baryons; Phi400 is read from the solved field:
- S-glob: rho(R, z) -> s rho(R, z) everywhere, s = rho_census / rho_row(R0, 0). (A lighter or heavier galaxy.)
- S-loc: rho(R, z) -> [1 + (s - 1) exp(-(R - R0)^2 / (2 (1 kpc)^2))] rho(R, z). (Only the solar annulus changes; the
  galaxy's global pull stays.)
C-own in way S is the row as it is (ODF1 on f = 1; MPD1's f = 2 numbers are quoted beside).
Model sigma in way S: the grid-convergence difference of K4 below (zero if K4 passes), in quadrature with the
measurement's sigma. The census values carry no sigma in way S (the rescaled baryons are the count, taken as exact);
the spread between censuses is the systematic, and the rule requires every census.

**Way A (additive; D4 made frozen).** Phi_total = Phi_b(count) + dPhi_cold(row), for every pair of a baryon count and a
row's cold share, rows and counts crossed:
- counts: each of the five rows' own baryons-alone Phi400 (sigma 0), and C-W (265.0, sigma 16.0);
- cold shares: dPhi_cold of each of the five rows (from the f = 1 C-own solves of this lane).
sigma = sqrt(sigma_meas^2 + sigma_count^2). Way A is not self-consistent (a cold share belongs to its own baryons); it is
the reading most generous to the model when the lightest count is paired with the smallest cold share, and that is why
it is scored.

## 4. The score and the words

n = (Phi_total - measured) / sigma (model above the measurement gives n > 0).
A case (way, row, census or pair, footing) is **in tension** when n > 3 against W-A AND n > 3 against W-B.
A case is **allowed** when n < 2 against W-A OR n < 2 against W-B.

Words for ODF1's flattened shape, per footing (canonical and alt each get a word):
- **POTENTIAL AT 400 PC EXCLUDES THE FLATTENED SHAPE**: every case of way S (5 rows x {C-own, C-McKee S-glob, C-McKee
  S-loc, C-HF S-glob, C-HF S-loc} = 25) and every case of way A (6 counts x 5 cold shares = 30) is in tension.
- **NOT EXCLUDED**: at least one case of way S is allowed.
- **CANNOT TELL**: anything else (including: way S all in tension but a way-A case not).
Printed beside, information: the smallest n over all cases of each way, with its case; baryons alone on every rescaled
count (its n against W-A and W-B); MPD1's round reading and predicted halo (quoted, not recomputed).

## 5. Known answers, convergence, sabotage

- **K1** ODF1 on C-own at f = 1 reproduces MPD1's f = 2 Phi400 (460.6 / 483.5 canonical / alt, McMillan row) to 1 %, and
  all ten C-own cases to 1.5 %.
- **K2** every rescaled baryon model has rho_b(R0, 0) equal to its census value to 1e-6 relative, and S-loc leaves rho_b
  at R = R0 +- 5 kpc within 0.1 % of the row's.
- **K3** baryons alone (Newtonian solve on the same grid) on the McMillan row gives Phi400 within 1 % of MPD1's 308.5.
- **K4 convergence**: the way-S case with the smallest n against W-A, on each footing, is re-solved on grid f = 2; if
  Phi400 changes by more than 3 %, the difference is added in quadrature to the model sigma of every way-S case of that
  footing and the words are read again with it.
- **Sabotages (must bite):** S1 the rescaling factor not applied (K2 must fail); S2 a0 doubled in the ODF1 solve (K1 must
  fail); S3 the potential integrated to 40 pc instead of 400 pc (K3 must fail). One that does not bite makes the lane
  word NOT SOUND (the numbers are still printed).

## 6. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (the measurements and C-W, with places). No theorem is
claimed; no Lean file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot turn
a word.
