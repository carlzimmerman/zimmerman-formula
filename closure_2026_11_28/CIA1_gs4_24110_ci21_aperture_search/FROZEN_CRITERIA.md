# CIA1 FROZEN CRITERIA: a post hoc aperture and window search for [CI](2-1) in the GS4_24110 release cube

Committed alone, 2026-11-28, before any script of this lane and before any pixel is read beyond what the governing run printed.
TEST lane, POST HOC, INFORMATIONAL. It has no verdict weight and adopts nothing. kappa = 1/2 FITTED; one disc excludes no
model; not theory closed. Nothing here says the data favour the framework.

## 0. What this is and is not

The governing plan is `campaign_fresh_gravity/CFG809_gs4_24110_ci21_scoring/` (owner decision 2026-10-20). Its run on the release
(`finish_2026_11_04/FN2_dated_tests/RESULT_2026-11-28_GS4.md`, commit 0c6d990ab2) reads: [CI](2-1) NOT DETECTED, 3 sigma limit
log M_gas < 11.20 in a circle of radius R_e = 0.88", NO SIDE on 8 of 8 branches. **That stands whatever this lane finds.**

The owner asked on 2026-11-28, after that result, for the cube to be worked harder. This lane does that with every choice fixed
here first: smaller apertures, a centre on the dust continuum, narrower and offset velocity windows, and a false-positive rate
measured on the cube itself. A positive result is a lead for follow-up, never a detection under CFG809, and no model is described
as supported or disfavoured.

## 1. Disclosure: not blind

Read before writing this file, all from the five governing outputs: the 2 sigma mask flux 0.0715 Jy km/s (40 px, out to 0.51");
ring rms 0.0165; literal S/N 4.3 and selection-aware S/N -0.3; the limit S dv < 1.163 Jy km/s; continuum peak S/N 6.1, 545.5 uJy,
beam-convolved FWHM 0.246" x 0.140", R_e 0.78 kpc; beam 0.149" x 0.102", pixel 0.0200", channel 4.3 km/s, coverage -1607 to
+453 km/s. Those numbers shaped the choices below (small apertures, a continuum-centred branch). **Not read:** any image,
spectrum or moment map by eye; any aperture, centre or window other than the governing run's.

## 2. Data

The two files of the release, pinned by SHA-256 (the script stops on any other bytes): cube `c7653ba38ca5f3298e882ac5e400c4953bdd560c3d28873ca8797998e013776a`,
continuum image `ab662d529a935cebd1534bfbf6723ec802508927774ba76e34ee7bfcaf5e4a88`. Read through the governing harness's own
I/O functions (`cfg942_common.py`), imported and not edited. Velocity: radio convention about the plan's 270.0057 GHz (z = 1.9975).

## 3. The grid (nothing is added after the first number is printed)

- **Centres.** C0: the plan's catalogue position. C1: the brightest pixel of the release continuum image within 0.88" of C0
  (found from the continuum image alone).
- **Apertures.** Circles of radius 0.15", 0.20", 0.30", 0.50" and 0.88". 0.30" is the record's own pre-data compact case (the
  R7 forecast in the harness self-test); 0.15" is about one beam; 0.88" is the governing aperture.
- **Windows.** Half-width W = 100, 150, 200, 300 km/s; centre v0 = -200, -100, 0, +100, +200 km/s (the plan's own tolerance on
  the line redshift, +-0.002, is +-200 km/s). Only cells with v0 + W <= 450 km/s are formed, because the cube ends at +453: 19 cells.
- **Aperture flux.** Sum of the moment-0 pixels inside the circle divided by the beam area in pixels (the harness formula).
- **Continuum subtraction.** Mode P (primary): per pixel, the median of all channels with v < -600 km/s (the plan's line-free
  channels), the same for every cell. Mode E (limits only): no per-pixel subtraction; the aperture's flux in the release continuum
  image, times the window's channel count and width, is subtracted, with no fitted scale. E is formed only if the two files share
  pixel size and grid and their beam areas agree within 10 per cent; otherwise it is skipped and said so. E removes the noise that
  the 233-channel median adds, but a continuum brighter at 270 GHz than in the image leaves a positive residual, so E can only make
  a limit weaker than the truth and is never used for candidate status.

## 4. Noise and the null

- **Off-source positions.** A square lattice of step 38 px (0.76") about C0; the positions between 2.5" and 6.5" from C0. The
  same aperture, mode and cell are evaluated at every one.
- **Noise.** For each mode, cell and radius, sigma is the standard deviation (ddof 1) of the off-source fluxes. The cube is
  primary-beam corrected, so noise rises outward and this pooled sigma overstates the noise at the centre. No correction is
  applied: limits are conservative.
- **S/N** is flux over that sigma, at the target and at every off-source position alike.

## 5. Readings

- **Primary cell (one reading, no trials):** mode P, centre C1, radius 0.30", W = 300, v0 = 0. If S/N >= 5: "DETECTED IN THE
  PRIMARY POST HOC CELL (not a detection under CFG809)". Otherwise a limit.
- **Search (mode P only):** T = the largest S/N over both centres, five radii and 19 cells (190 cells). The null is T computed
  the same way at each off-source position (the two centres keep their separation). p_global = (1 + number of off-source
  positions with T at least the target's) / (1 + number of positions). **CANDIDATE** if p_global <= 0.01; **STRONG CANDIDATE**
  if also the best cell's S/N >= 5; otherwise **NO CANDIDATE**. The most negative excursion is graded the same way; if it reaches
  p <= 0.01 the cube has baseline structure and the search is NOT DIAGNOSTIC.
- **Limits.** At W = 300, v0 = 0, for every radius, centre and mode: S dv < max(S, 0) + 3 sigma (conservative; the governing
  convention, 3 sigma alone, is printed beside it). Gas mass by the plan's CI21 route unchanged (T_ex 25 K; X_CI 1.9e-5 primary,
  3.0e-5 branch). Headline: the primary cell. A limit bounds the [CI](2-1) flux **inside that aperture**; it bounds the galaxy's
  gas only if the gas is inside it (the stars' R_e is 0.88"). Information beside it: the same limit divided by the fraction of
  the continuum's beam-convolved Gaussian that falls inside the aperture ("gas distributed like the dust").
- **Narrow-line limits** (W < 300) are printed as information: they hold only if the line is narrower than the window.

## 6. What each limit is compared with (declared now)

1. The governing wording rule, through the harness's own function: Delta_v rows and sides for the CI21 route with the new limit,
   both footings, both stellar masses, both sealed shapes, all four models. By AG5's pre-data power finding the expected answer
   is NO SIDE everywhere.
2. The count of sealed gas requirements above the limit, over the six seals that name this galaxy (162 numbers). A requirement
   above a limit means that model needs more gas than is seen inside the aperture. A count, no wording.
3. The public routes re-quoted from CFG572: CO(4-3) 10.95 (10.78 to 11.12), dust 10.51 and 10.68, [CI](1-0) < 10.28 and < 10.08.
   Each is labelled "above the limit" or "below the limit". If the limit is more than 0.2 dex (the plan's route systematic) below
   the CO(4-3) value: "the compact CI21 limit does not hold the CO(4-3) gas mass, unless that gas extends beyond the aperture
   or X_CI is lower". No model statement follows from it.
4. **Reading B, no new pixels:** Delta_v for the two detected public routes (dust 10.51, CO(4-3) 10.95) with the gas placed at
   the measured continuum size (exponential, R_g = 0.776 / 1.678 kpc) beside the plan's R_g = R_d, by the harness's function and
   wording rule, nu_mono kernel. The plan's gate G3 does not allow a dust size, so this is post hoc and is reported whichever
   way it moves the framework's rows.

## 7. Controls (a failed control is kept, reported, and makes the lane NOT DIAGNOSTIC)

- **K1** file hashes as section 2; the harness's own K1 (every frozen file and seal) passes.
- **K2** known answer: the harness's moment map and ring apertures reproduce the governing limit, 1.16305 Jy km/s, to 1 part in
  10^4; this lane's own reader reproduces the harness's moment map (largest difference below 10^-3 of the map's noise).
- **K3** injection: a source with the continuum's beam-convolved shape and 0.40 Jy km/s, added at 8 positions 4.5" from C0;
  the mean recovered flux in the 0.30" aperture is within 10 per cent of the injected flux times the enclosed fraction.
- **K4** at most 3 per cent of off-source positions have |S/N| > 3 in the primary cell.
- **MUTATE twin** (`--mutate`, separate outputs): a source with the continuum's shape, a 300 km/s FWHM line at v0 = 0 and the
  [CI](2-1) flux of the CO(4-3) route's gas mass (log M_gas 10.95 at X_CI 1.9e-5) is added at C1 before measuring. The twin bites
  (exit 1) if the primary cell then reads S/N >= 5 and the search reads CANDIDATE. If it does not bite, this lane could not have
  seen that much compact gas, and that is the lane's result.

## 8. Not allowed

Any verdict word for a model; pooling footings, stellar masses, routes or this disc with another; an aperture, centre, window or
mode chosen after its number is seen; quoting the best cell of the search without p_global; quoting a mode E number as a
detection; "theory closed". Anything changed after the first number is printed is listed under Departures in the result note.

## 9. Outputs

`cia1.py` (with `--mutate`), `cia1.out`, `cia1_results.json`, the `_MUTATE` twins, `RESULT.md`. No FITS file enters the repo.
