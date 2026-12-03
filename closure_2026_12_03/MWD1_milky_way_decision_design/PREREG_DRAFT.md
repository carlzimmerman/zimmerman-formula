# MWD1 PRE-REGISTRATION DRAFT (NOT IN FORCE): a Milky Way curve from Gaia DR4 built to make LFL1 decide

2026-12-03. **Draft for the owner. Nothing here is frozen. No new star has been read by this lane.** On the owner's
approval in words it is copied, with the approval quoted, to `FROZEN_CRITERIA.md`, committed alone, and only then is
any code of the run written or any new row fetched. kappa = 1/2 and the share 5.41 FITTED; footings never pooled; not
theory closed. Nothing here says the data favour the framework. Self-built only.

## 0. The answer first

**No design available from Gaia DR4 makes LFL1 decide.** At the best plausible errors inside 27 kpc, a preference word
(either way) comes out in about 1 case in 6 (2 % per point) to 1 in 4 (0.5 %) when the truth is drawn from what
today's DR4 curve allows; LEVEL is the expected word whichever prediction is true. It reaches about even odds only with
outer points at 3 % from 30 to 60 kpc, which no DR4 halo tracer delivers (OCR1's frozen forecast: 0.6-0.7 sigma).

Why, in three lines (MAP.md sections 3, 4, 6):
1. Once each model takes its baryon scale (and the halo its best of four masses), form B and the predicted halo
   differ by 0-3.5 % inside 27 kpc, mostly a near-constant offset that LFL1's normalisation absorbs. What is left is
   smaller than LFL1's own 2 % model floor. If a new measurement reproduced today's curve, no error level would give
   a word: |Delta| stays below 2.
2. Inside 22 kpc DR4's random error is already 0.2-0.8 % per bin. More stars cannot help there.
3. The systematics that change the curve's shape are about the size of the model difference. The dropped cross
   term, the wedge and the tracer density profile are each about 1 % per 10 kpc. An outer-disc ridge (PROVISIONAL
   reading of arXiv:2612.01379) pulls the curve down by up to 20 km/s beyond 18 kpc. The decline the DR4 curve shows
   at 18-25 kpc sits exactly there.

**The dominant irreducible systematic.** Inside 27 kpc: the Jeans-equation shape terms and disc disequilibrium (cross
term / vertical density gradient, non-axisymmetry, the outer-disc ridge), against model differences no larger than
LFL1's 2 % floor. Beyond 27 kpc: the halo tracers' density slope and velocity anisotropy (OCR1: "more stars do not
help"), plus the LMC's pull, which no registered pipeline models.

**Recommendation: do not fetch for a decision.** If the owner wants the long shot anyway, design B below is the only
one with new information. Its word is INFORMATION beside SB1's (decision 2026-11-25 gives P2 one self-built
analysis), unless the owner decides otherwise when freezing.

## 1. What is scored, unchanged

LFL1 (`closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py`, criteria a191b4f001, DOI 10.5281/zenodo.24641587)
and MWB1 (`closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py`), run unchanged with `--score` on the new
measurement file: the vector word per footing (FORM B PREFERRED at Delta >= +9, PREDICTED HALO PREFERRED at
Delta <= -9, BOTH EXCLUDED, LEVEL), its four-R0 rule, and the scalar rows. Every word carries "self-built only".
Fitted parameters are printed beside every word: form B, none fitted to a rotation curve (kappa = 1/2, 5.41 fitted
elsewhere); the halo, none fitted to a rotation curve (best of four preset masses; Dutton-Maccio c; Cautun+20
contraction); both minimise the same baryon scale in the census band; MWB1's NFW has two parameters fitted to DR3.

## 2. The designs and their power

Power is computed with the registered scorer's own chi-squared (`odds/mwd1_odds.py`, equal to MWB1's `chi2_min` to
8e-16). Two versions: **fixed truths** (`odds/mwd1_power.out`, 300 mocks each) and **posterior-predictive**
(`odds/mwd1_ppower.out`, 400 mocks each: form B's baryon scale, or the halo's mass and baryon scale, drawn from today's
DR4 curve's own likelihood). Noise = the design's measurement covariance; the 2 % floor is the scorer's and is not
drawn. The word is taken at the analysis R0 only; the registered four-R0 rule can only turn a preference into LEVEL,
so these chances are upper bounds. The mock systematics are drawn independently per point. That treats coherent
tilts as random, which is optimistic for a shape test.

| design | errors per point (inside 27.5 kpc / beyond) | normalisation |
|---|---|---|
| D0 | as registered for SB1 (bootstrap + 3 %; 15 % beyond 22 kpc) | 3 % |
| D1 | DR4 bootstrap + 2 % | 1 % |
| D2 | DR4 bootstrap + 1 % | 1 % |
| D3 | DR4 bootstrap + 0.5 % | 0.5 % |
| D4 | D2, plus 7 points at 30-60 kpc at 5 % | 1 % |
| D5 | D3, plus 7 points at 30-60 kpc at 3 % | 0.5 % |

**Posterior-predictive chance of each word (canonical / alt):**

| design | form B true: FORM B PREFERRED | form B true: LEVEL | halo true: HALO PREFERRED | halo true: LEVEL |
|---|---|---|---|---|
| D0 | 0.02 / 0.01 | 0.97 / 0.98 | 0.00 / 0.06 | 0.99 / 0.93 |
| D1 | 0.14 / 0.04 | 0.86 / 0.96 | 0.14 / 0.15 | 0.85 / 0.85 |
| D2 | 0.17 / 0.09 | 0.82 / 0.91 | 0.18 / 0.17 | 0.81 / 0.82 |
| D3 | 0.26 / 0.20 | 0.74 / 0.80 | 0.38 / 0.24 | 0.62 / 0.76 |
| D4 | 0.28 / 0.16 | 0.71 / 0.84 | 0.35 / 0.46 | 0.65 / 0.55 |
| D5 | 0.61 / 0.38 | 0.39 / 0.62 | 0.61 / 0.54 | 0.39 / 0.46 |

A wrong-way word (FORM B PREFERRED when the halo is true, or the reverse) did not occur in these posterior-predictive
mocks; in the fixed-truth mocks it occurred in under 0.5 % of draws.

**Expected error per radial bin** for the design worth considering (B, section 3), from `map/BUDGET.md`:
- 6-22 kpc: random 0.2-0.8 % (as today); shape systematics about 1 % per point (cross term, wedge, density profile);
  normalisation 2.1 %.
- 22-27.5 kpc: random 1-2 % if the tracer count rises from 66 to over 1,000 (unknown until counted); systematics
  3-10 % (the ridge).
- Beyond: nothing from disc giants.

Design B therefore sits between D1 and D2, with the 22-27.5 kpc bins limited by the ridge, not by stars. **Expected
word: LEVEL on both footings, with a chance of about 0.1-0.2 of a preference either way.**

Fixed-truth rows worth knowing (`odds/mwd1_power.out`): with form B at the light edge of the baryon band (s = 0.895),
D1 already gives FORM B PREFERRED in 0.89 (canonical) / 0.49 (alt) of mocks. With the 1.38e12 halo true, D3 gives
PREDICTED HALO PREFERRED in 0.65 (canonical). At the baryon scale and mass today's curve picks, no inner design exceeds
0.03 for either preference.

## 3. Design B (the only one with new stars): an independent DR4-native disc-giant curve

- **Tracers.** `gaiadr4.gaia_source` stars with a valid DR4 radial velocity (84.7 M in all; G_RVS <= 16), giants by
  DR4's `logg` (GSP-Phot / GSP-Spec) below 2.2 with a colour cut, inside the +-30 deg wedge about the Sun-centre
  line, |b| < 15 deg. APOGEE stars are kept, but the curve uses DR4 RVs throughout (one RV system).
- **Distances.**
  - Primary: XP spectrophotometric distances from Zhang+23 (trained on LAMOST, independent of Ou+24's APOGEE
    parallaxes; 220 M stars, 41 GB).
  - Bracket: DR4 `distance_gspphot` (its quality for distant giants is undocumented; information only).
  - DR4 parallaxes, with `tentative_parallax_bias` subtracted, are used only in a distance-scale gate. For stars with
    parallax S/N > 10, the median of parallax x d must lie in [0.97, 1.03], else NO VERDICT (DISTANCE SCALE). The
    window is 3 % because a 5 % scale error moves V by about 10 km/s.
- **Estimator.** SB1's (Ou+24 Eq. 5) with three repairs fixed now:
  - the <v_R^2> scale length fitted only over bins with R <= 27.5 kpc and at least 20 stars (the DR4 defect);
  - the cross term included at its spherical-alignment value, with 0 and the full measured value as brackets;
  - the covariance correction kept, with the five-lowest-S/N trim as a bracket.
  - Bins: 0.5 kpc from 6 kpc, widened to at least 20 stars; bins beyond 27.5 kpc are not passed (P2 only).
- **Measurement file (MWB1 schema).** sigma_stat per bin = bootstrap half-width in quadrature with the frozen
  bin-to-bin systematic: the per-bin half-range of the cross-term, wedge (+-15 / +-45 deg) and HNU (2.5 / 3.5 kpc)
  brackets. norm_frac = the quadrature of the coherent terms (R0 with v_y scaled, v_y +-3, h, distance scale), about
  0.021. Frozen as formulas now, so the numbers come out of the run, not a choice.
- **Systematic brackets (FRAGILE if any changes the word).** R0 8.122 / 8.275 (LFL1's own rule), wedge +-15 / +-45,
  HNU 2.5 / 3.5, cross term 0 / full, |z| < 0.5 kpc, distances GSP-Phot instead of XP.
- **Mock test (gate, before any DR4 velocity).** A synthetic catalogue on the real sample's positions, magnitudes and
  errors, with velocities drawn from a Jeans-consistent disc in a known potential (agama's quasi-isothermal DF if
  installed; otherwise a Gaussian velocity ellipsoid with sigma_R exponential in R, stated as the weaker test). Three
  truths: form B canonical at s = 1, the 1.17e12 halo at s = 0.895, and today's DR4 curve shape.
  - PASS: per-bin bias <= 0.5 % inside 22 kpc and <= 1/3 of the claimed error beyond, and pull sd 0.8-1.25.
  - FAIL: NO VERDICT (KNOWN ANSWER), with the as-computed word printed after it.
- **Twins (must bite).**
  - T1: a form B mock must not read PREDICTED HALO PREFERRED, and a halo mock must not read FORM B PREFERRED.
  - T2: MUTATE v_phi x 1.02 must move V by 2 % +- 0.2 %.
  - T3: a 5-star outlier bin injected at 60 kpc must move no scored bin by more than 0.2 km/s (the defect repair bites).
  - T4: LFL1_MUTATE=1 run on the file must swap the word.
- **Blindness.** No DR4 velocity of the new sample is read before the gate, twins and criteria hash are committed.
  The SB1 curve is known to everyone writing this, so design B is not blind to the answer's neighbourhood. That is
  stated beside its word.
- **Lean.** A certificate of the word rule as applied (LFL1's, unchanged) and of the gate's PASS rule, with a twin that
  must fail, before any deposit.

**Designs considered and not recommended.**
- **A, zero fetch:** SB1 with the repairs and the mapped error model. Not a test: today's curve is known, and its word
  at those errors is already computed (MAP.md section 6: Delta -1.2 / -0.9, LEVEL).
- **C, outer extension 27.5-60 kpc:** owned by the running lane OCR1 (owner-run fetch). It is not duplicated here;
  its own frozen headline expects LEVEL. A combined inner + outer LFL1 vector (D4 / D5) would treat OCR1's four
  correlated halo points as independent, which OCR1's criteria forbid using as a word.

## 4. Third-party DR4 curves

None found as of 2026-12-02 evening (ESA paper list, arXiv astro-ph.GA 2 December, searches; PROVISIONAL,
`products/PRODUCTS_SCAN.md` section 4). LFL1's window is open to 2027-12-31. When one appears, it is scored by LFL1's
registered rule as a published analysis, labelled "published, independent", and printed beside the self-built word.

## 5. Data and the GO line (only if the owner wants design B)

- **Products (from the DR4 data model, PROVISIONAL reading).**
  - `gaiadr4.gaia_source` columns: source_id, ra, dec, l, b, parallax, parallax_error, tentative_parallax_bias,
    pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, radial_velocity, radial_velocity_error,
    phot_g_mean_mag, phot_bp_mean_mag, phot_rp_mean_mag, ruwe, logg, mh, distance_gspphot.
  - Selection: the RV, wedge, |b| and colour WHERE of section 3.
  - Estimate 5-15 M rows, 2-5 GB, by logged-in chunked TAP jobs (3 M-row cap). A COUNT query runs first and the
    fetch stops if it exceeds 20 M rows.
  - The Zhang+23 XP catalogue (41 GB, Zenodo), kept outside the repo.
- **Draft GO line (to be appended to `dr4_push_2026_11_05/DP3_release_day/OWNER_APPROVAL_DR4.md` only after the
  owner's words in chat):**

  `GO MWD1 FETCH <date> owner "<owner's words>": lane MWD1 design B as frozen in closure_2026_12_03/MWD1_milky_way_decision_design/FROZEN_CRITERIA.md (sha256 <...>): one COUNT query, then logged-in chunked TAP jobs on gaiadr4.gaia_source (the columns and WHERE of criteria section 5; stop above 20 M rows; about 2-5 GB) and the Zhang+23 XP parameter catalogue from Zenodo (about 41 GB), both kept outside the repo; information only beside SB1, self-built only; no other table; no wide-binary file touched; the release-day session's login used only through the DP9 hook, never read by this lane.`

## 6. What this draft does not change

LFL1, MWB1, CFG553's sealed predictions, SB1 and its amendments, the release-day words (LEVEL / NOT DIAGNOSTIC), decision
2026-11-25, and OCR1. The post hoc odds in MAP.md section 5 carry no weight.
