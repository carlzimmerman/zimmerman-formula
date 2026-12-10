# FMX1 frozen criteria (2026-12-09): a 3-D HI forward model that passes its controls, then the Gault+2021 HUD cubes

TEST lane on Carl's words in chat 2026-12-09, "Yes, start it" (answering "Should I start a lane to build that model and
grade the Gault cubes?"). Adopts nothing; changes no gate word (10/5/2; that is Carl's decision). kappa = 1/2 and 5.41
FITTED. Footings canonical / alt, never pooled. Law nu(y) = 1/2 + sqrt(1/4 + 1/y). Cold dark energy is a gravitating
field component, never a particle. Committed alone, before any FMX1 code or number. Any later change is a numbered
entry in `DEPARTURES.md`.

Not blind. Known to the author: RHC1 (criteria 5dd075dfbd, result 3ec0da2189 / 864570388d): FM v1 on 9 Gault HUDs
median Delta -0.79 / -0.83, paired shift vs RAW10 -0.28, law-mock bias -0.11 on the 13 passing Gault-template mocks; K2
failed under v1-v4 (v1: 0.059, DDO 168 0.136, DDO 87 0.186; v4: 0.046, DDO 87 0.109); half-beam V nodes zig-zag;
morphology and kinematics read DDO 87 / DDO 168 tilts 10-15 deg low at HUD-like resolution; one-beam V nodes with the
right tilt recover SPARC to 0.03 dex. RAW10 single-dish rows (-0.507 / -0.545 on 91 rows). AGC 114905 RAW_CUBE i 25 +- 4,
-0.837 / -0.876. AGC 748816 (MALS, not public) near the law at its 29 deg HI tilt (MLS1, information). The lane must
decide between these readings; it is not built to reach either.

## 0. Data

Only files already on disk, hashes in RHC1's `MANIFEST.sha256`: Carl's Gault+2021 HIimages.tar.gz (11 reduced VLA HUD
cubes, `raw/gault2021/DataCubes/`), the three LITTLE THINGS natural-weighted cubes (DDO 154, DDO 168, DDO 87), and the
record's AGC 114905 C+D cube. Read in place from RHC1's git-ignored `raw/`; nothing copied into git. No new download
without Carl's typed GO.

## 1. Version budget and freeze

- FM v5 is built in `fm5.py` (RHC1's `fm.py` imported for I/O, beam, mask, baryons; not edited).
- **At most 3 versions before the freeze: v5a, v5b, v5c.** v5a is specified in section 2 now. v5b and v5c are allowed
  only after a version fails a control, each with its diagnosed reason written in `DEPARTURES.md` and committed BEFORE
  that version is run on any control.
- Controls K2, K1L and K1V (section 4) are run on each version in turn. **The first version that passes all three is
  frozen**: `FREEZE.md` (version, sha256 of `fm5.py` and the run script, every control number) committed BEFORE any
  Gault HUD cube is fitted with any v5 version. If none of the three passes, v5c is frozen anyway, the word is NOT
  EVALUABLE on both footings, and the HUD numbers are information.
- No version change after the freeze. No Gault HUD cube is fitted by any v5 version before `FREEZE.md` is committed
  (only headers, rms, masks and moment-0 extents may be read for the mock set-ups, as RHC1 did).

## 2. FM v5a (specified now)

Diagnosed defects of v1-v4 and the fix for each (RHC1 D1, D4):
- **Zig-zag** (V and ring density on the same half-beam grid trade off): V nodes every ONE beam major axis; the face-on
  surface density Sigma(R) on its own grid every half beam, solved by NNLS at each step (kept, so the moment-0 shape still
  constrains the tilt; no local normalisation, which discards it, D4 d).
- **Point tilt wrong by 10-15 deg at 2-4 beams** (both morphology and kinematics): no point tilt. The inclination is a
  grid, i = 12, 15, ..., 84 deg (25 values). At each grid i the 3-D fit is run with i fixed and v_sys, PA (within +-45 deg
  of the moment-1 PA), sigma (2-40 km/s) and the V nodes free. chi2(i) = sum of squared (model - data)/rms over the fit
  region divided by the beam area in pixels (RHC1's correlated-noise scaling). **Posterior** p(i) proportional to
  sin i x exp(-(chi2(i) - min chi2)/2) (isotropic orientations, no optical or morphology prior). Every per-galaxy number
  (V_c(R), Delta) is the posterior-weighted median over the grid; the 16-84 % interval is reported.
- Mask, fit region, thickness (z0 0.3 kpc), channel integration, beam convolution, asymmetric drift
  (V_A^2 = sigma^2 R / b, b from an exponential fit to the fitted Sigma), baryons and Delta: exactly RHC1 sections 2-4,
  with Delta evaluated at the V nodes (outer nodes: R >= R_last / 2 and R >= one beam).
- Quality (before a Delta is read): >= 2 V nodes; R_last >= 1.5 beams; the posterior-mode fit converged; sigma not at a
  bound at the mode; model / masked-cube flux 0.6-1.4 at the mode.

v5b and v5c may change only the items diagnosed (examples on the record or in the literature: a parametric rotation
curve such as Polyex for 2-beam discs, the chi2 scaling, the Sigma grid, the drift term). Section 3-6 stay fixed.

## 3. Mocks (Gault set-ups)

Generator: RHC1's `mock.py` cloud generator (independent of FM's basis code), with the set-up of each of the 11 Gault
cubes in turn (beam, pixel, channel grid, robust rms, D, RAW10 baryons where the galaxy has a RAW10 row, else the
targets.csv values), and the HI disc matched in size: exponential gas disc with R_g = R_HI / 3, truncated at R_HI, where
R_HI is the deprojection-free half major extent of that cube's own 3-sigma mask at the moment-0 level (read from the mask
footprint, not from any fit), and M_HI from the cube's masked flux. sigma 8 km/s; z0_true uniform 0.1-0.5 kpc; PA
uniform. **i drawn isotropically (cos i uniform) in [20, 80] deg.** Seeds 20261210 + j.
- **K1L**: 44 law-obeying mocks (4 per Gault set-up; planted form B canonical, true Delta 0).
- **K1V**: 22 law-violating mocks (2 per set-up) planted at V_c^2 = 10^-0.60 x the law's (true Delta -0.60 at every
  radius, canonical).
The ~11 mocks per inclination quartile give the recovery table by true i (20-35, 35-50, 50-65, 65-80): information, and
it says whether low-i HUDs are recoverable at all.

## 4. Controls (all must pass for a word)

- **K-unit**: RHC1's disc test (disc_gN vs expdisc_gN to 1 % at 0.5-4 R_d) passes.
- **K2** (unchanged from RHC1): DDO 154, DDO 168, DDO 87 brought to HUD-like resolution exactly by RHC1's `prep_lt`
  (beam FWHM = R_last / 4); V_FM = posterior-median V_c at SPARC's radii inside the last V node, against SPARC Vobs.
  **PASS if the median over all compared points of |log10(V_FM / V_SPARC)| <= 0.05 and no galaxy's median exceeds
  0.10.** Information beside it: the same at beam FWHM = R_last / 2.5 (closer to the HUDs' 2-3.5 beams).
- **K1L** (redefines RHC1's K1; reason: RHC1's K1 mocks were up to 3 x larger than the HUD discs they borrowed, so 17 of
  30 failed quality on size, and it graded one mean with no use of the bias. Here the mocks are sized to each cube and
  the bias enters the word). **PASS if >= 75 % of the 44 mocks pass quality, the mean recovered Delta of those that pass
  B satisfies |B| <= 0.10, and the fraction whose true i lies inside the 16-84 % posterior interval is 0.45-0.95.**
- **K1V**: **PASS if >= 75 % pass quality and the mean recovered Delta of the passing mocks minus B is within 0.15 dex
  of -0.60** (the model can see a planted deficit of the HUD size).
- **K0 (information, not a control)**: AGC 114905's record C+D cube, i posterior and RAW_CUBE's row formula as RHC1 K0.
  Reason: its true value is not known (RAW_CUBE is another reduction of the same galaxy), so it cannot certify a method.
- **MUTATE** (must fail): (a) K1L graded with a0 x 10 must FAIL its |B| line; (b) the resolved-HUD median must move by
  more than 0.10 dex under a0 x 10 (both footings), else the run is VOID.

## 5. HUD run and numbers (after FREEZE.md)

All 11 Gault cubes plus the record's AGC 114905 C+D cube (reported beside, not counted twice: the Gault cube counts).
Distances and baryons exactly as RHC1 (`targets.csv`, RAW10 recipe). Per galaxy: i posterior (mode, median, 16-84 %),
V_c(R), Delta per footing (posterior median and 16-84 %), bare Newton, quality. Then:
- n = HUDs passing quality; M = median per-galaxy Delta (per footing).
- **Paired shift** vs RAW10 single-dish rows: median of (Delta_FMX1 - Delta_RAW10) over the galaxies with a RAW10 row.
- **Shift vs RHC1 v1** on the same galaxies (information).
- **LCDM like for like**: LCU1's `run_lcdm` read-only, exactly as RHC1 / LAW2 (8 combinations, seed 11), objects from the
  posterior-median outer V nodes and FMX1's baryons.

## 6. Words (per footing, frozen)

Null for "the HUDs obey the law": the K1L recovered Deltas (passing mocks). p = fraction of 10 000 resampled medians of
n law-mock Deltas (with replacement, seed 20261210) that are <= M. B = K1L mean.
- **NOT EVALUABLE** if any of K-unit, K2, K1L, K1V fails, or n < 5, or MUTATE (b) voids the run.
- **STANDS**: p < 0.01 and M - B < -0.10 (the resolved HUDs sit below the law beyond the mock bias).
- **ARTEFACT**: p >= 0.05 (consistent with the law once resolved).
- **UNDECIDED** otherwise (stated as neither).
The lane's own reading only.

## 7. By-hand guess (written now, before any number)

K2: roughly even odds to pass with one-beam V nodes and a tilt posterior (the posterior will be wide for DDO 87).
K1L bias: -0.05 to -0.15 (low-i mocks pull V down when the posterior leans to higher i under the sin i prior).
HUD median: -0.5 to -0.7 per footing; paired shift vs RAW10 -0.1 to -0.2; word STANDS if controls pass, with the
low-i quartile poorly recovered (wide posteriors). LCDM fails low.

## 8. Outputs

`fm5.py`, `fmx1_run.py` -> `fmx1_<step>.json / .out` (+ `_MUTATE`), `fmx1_table.csv`, `FREEZE.md`, `DEPARTURES.md`,
`RESULT.md` (verdict first, plain words), `FMX1.lean` (tally and words as integer comparisons, x 1000 dex) with its
compile output. Heavy runs checkpoint per galaxy / mock and exit cleanly on SIGTERM. No home paths, usernames or emails
in any file. Raw cubes stay out of git.
