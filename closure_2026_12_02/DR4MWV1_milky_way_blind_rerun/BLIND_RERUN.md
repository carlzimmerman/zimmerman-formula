# DR4MWV1: blind re-run and independent check of SB1's Gaia DR4 Milky Way curve and its two scorers

Written 2026-12-02 (Gaia DR4 release day) by an Opus 5.5 subagent acting as an independent checker for a lead session.
Read-only on the repository except this folder. No network (sockets disabled in every run, the registered scripts via a
`sitecustomize` in the scratch tree). No git command that changes anything. No frozen file edited. Every job under
1.5 GB (peak resident memory: SB1 curve 0.94 GB, single-candidate variant 0.85 GB, own checks under 0.5 GB).
kappa = 1/2 FITTED; footings never pooled. Nothing here says the data favour or disfavour the framework beyond the
scorers' own frozen labels.

**Blind status, stated plainly.** Part A was written before any file of the other session's result was opened. One
leak: the lead session's starting context showed this checker the subject line of the other session's result commit
(06cbd3ce2f), which names the labels, an infinite `<v_R^2>` scale length caused by a 62 kpc bin of 5 stars, and a post
hoc fit below 34.5 kpc with h 21.7 kpc. That text was seen before any run here. Everything in part A was computed from
the inputs by the registered code or by this folder's own code; the post hoc cut at 34.5 kpc is the same choice that
commit names, so it is not an independent choice.

## Part A (blind)

### A1. Inputs verified
- `sb1_pm_dr4.csv` sha256 171a0fca8a5b30cd...; `sb1_pm_dr4_single.csv` 49bb0fcf21627bba...; Ou+24 FITS
  02c932028149e5d4...; `sb1_curve_a2.py` 4b431be2...; scorer copies `mwb1_score.py` 661cc415..., `lfl1_score.py`
  32ca3d1f..., sealed CFG553 JSON f8bea44f..., decision f060081b..., SBP1 pinned files as LFL1 pins them;
  `smf1_build.py` 4b290aae.... All files used were byte copies in a scratch tree; none was run inside its lane folder.

### A2. Commands (scratch tree `W`; `OU` the FITS, `PM` the folder of the two CSVs; `PYTHONPATH=W/nonet` on each)
1. `cd W/sb1_scored && python3 -B sb1_curve_a2.py --catalog OU --run dr4 --pm PM/sb1_pm_dr4.csv`
2. `cd W/sb1_single && python3 -B sb1_curve_a2.py --catalog OU --run dr4 --pm PM/sb1_pm_dr4_single.csv` (A2.7)
3. `cd W/repo && python3 -B closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/smf1_build.py --run dr4 --input W/sb1_scored/sb1_dr4.json --out-dir W/smf_out`
   (and the same with `W/sb1_single/sb1_dr4.json` -> `W/smf_single_out`)
4. `cd W/repo && python3 -B closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py --score W/smf_out/sb1_dr4_mwb1.json`;
   `lfl1_score.py --score` the same file; then each of `sb1_dr4_mwb1_random_only.json` and the single-candidate file,
   each in its own call (six calls in all, all exit 0).
5. Post hoc, information only: `W/posthoc_h/sb1_curve_posthoc_h.py` = `sb1_curve_a2.py` with one line changed
   (`ok = (vR2 > 0) & (Rm < 34.5)`: the scale-length fit uses bins below 34.5 kpc), then steps 3-4 on its output.
Hashes of every output: `HASHES_BEFORE_UNBLINDING.txt` (timestamped 2026-12-02T15:35:02Z, before un-blinding).

### A3. The re-run (`mwv1_rerun_curve_scored.out`)
120,293 stars with finite astrometry; K2 PASS; disc sample 33,741 (DR3 gate 33,743); **41 bins** (DR3 40);
**`<v_R^2>` scale length inf** (DR3 21.4 kpc); slope 15-27.5 kpc -0.3386 +- 0.1695 (bootstrap), 15-22 kpc -0.3111.
Selected bins: R 8.22 v_c 229.40; 15.23 216.13; 20.23 201.87; 26.91 174.39; new last bin [34.5, 82.0) R 61.98,
v_c 519.62, N 5. SMF1 keeps 39 bins (6.25-26.91 kpc), drops 2 (30.86, 61.98).

Labels, verbatim (MWB1, scored file, both footings): every P2 row (P2_vector, P2_slope_15_22, P2_slope_15_27.5,
P2_V20, P2_Vc_R0) **NOT DIAGNOSTIC**. MWB1's detail (`mwv1_mwb1_detail.out`): chi^2 form B 7.72 canonical / 7.01 alt,
fitted NFW 6.06, N 39; slope 15-27.5 -0.3089 +- 0.0722 (MWB1's weighted estimator) against form B's band
-0.1573..-0.1374 (canonical) / -0.1454..-0.1264 (alt), so d_F 2.10 / 2.26 and d_NFW 1.75; V(20) 202.50 +- 8.81;
V_c(R0) 229.15 +- 9.80.
LFL1, scored file: vector **LEVEL** on both footings (form B 7.72 / 7.01; predicted halo 9.33 / 7.73 / 7.24 / 7.71 for
M200 0.85 / 1.01 / 1.17 / 1.38e12, best 7.24; Delta -0.48 canonical, +0.23 alt); P2_Vc_R0 and P2_V20 LEVEL.
NOT DIAGNOSTIC means the sealed scorer's thresholds do not separate form B from the fitted NFW on these errors; LEVEL
means the chi-squared gap between form B and the halo predicted in advance is below 9 in either direction.
Variants, no weight: random-errors-only file: MWB1 P2_vector, V20, Vc_R0 NOT DIAGNOSTIC, both slope rows **BOTH
EXCLUDED** on both footings (slope 15-27.5 -0.2592 +- 0.0163); LFL1 LEVEL (Delta -0.55 / -0.51). A2.7 single-candidate
(106,159 stars, disc 32,244): MWB1 every P2 row NOT DIAGNOSTIC; LFL1 LEVEL (Delta -0.49 / +0.17).

### A4. Independent input checks (`mwv1_input_checks.py`, own code, `mwv1_input_checks.out`)
- 120,293 data rows; pm_table: gaia_source 119,493, all_source_astrometry 800; no duplicate source_id or
  dr4_source_id; dr4_source_id differs from the DR3 id in 1,947 rows; no non-finite value and no exact zero in any
  numeric column; no |corr| > 1; no error <= 0; all 120,293 ids are in the catalogue; 16 catalogue stars have no row.
  These match the fetch report (written 120,293; 12 no counterpart + 4 pm_null = 16; from_gaia_source 119,493;
  from_all_source 800; dr4_id_differs 1,947; one 106,161 / several 14,136 in the report against n_candidates = 1 in
  106,159 written rows: the 2-row difference is the 4 dropped stars, not checked further).
- **K4 recomputed:** median |DR4 - DR3| pmra 0.03354, pmdec 0.03513 mas/yr, equal to the report's to the digits
  printed. Tails: 99th percentile 0.51 / 0.45, 99.9th 2.06 / 2.13 mas/yr; 612 rows differ by more than 1 mas/yr,
  43 by more than 5.
- Counterparts: median angular distance 0.047 mas; 23 beyond 60 mas, 17 beyond 120 mas, 6 beyond 1 arcsec (max 1,888
  mas); |magnitude difference| above 0.5 in 49 rows. The `mag_diff` column holds only non-negative values (min 1.9e-6),
  so it is the absolute difference; ESA's asymmetric window can be applied only as |dG| > 0.35 (58 rows); 66 rows are
  beyond 60 mas or outside it. Single-candidate file: 106,159 rows, K4 0.03210 / 0.03410.

### A5. Independent velocities (`mwv1_independent_curve.py`, `.out`)
Own ICRS -> Galactic matrix (Hipparcos), own Galactocentric frame (R0 8.178, z_sun 0.0208, v_sun (5.1, 247.3, 7.8),
Sun at x = -R0, tilt asin(z_sun/R0)), k = 4.74047 km/s per (mas/yr kpc), covariance by linear propagation (not Monte
Carlo). Frame check on DR3 columns against Ou's own `vr`, `vphi`, `vz`: median |diff| 0.032 / 0.005 / 0.117 km/s.
Own disc sample with DR4 proper motions: 33,741, the script's number. With the script's h (inf) and its bins:
| bin | N | mean v_phi (own) | v_c own | v_c script | diff |
|---|---|---|---|---|---|
| [8.0, 8.5) | 2324 | 222.57 | 230.54 | 229.40 | +1.14 |
| [15.0, 15.5) | 454 | 206.92 | 216.13 | 216.13 | +0.00 |
| [20.0, 20.5) | 64 | 195.30 | 201.87 | 201.87 | +0.00 |
Median |own - script| over 41 bins 0.003 km/s. Differences above 0.5 km/s only at [7.5, 8.0) (+4.37), [8.0, 8.5)
(+1.14) and [8.5, 9.0) (+1.51); next largest [27.5, 34.5) (+0.42). Cause (`mwv1_far_bin_and_cov.out`, which lists the
first two): in those bins five stars
with parallax S/N about 1.5 (0.5 for one) carry 99 % of the Monte Carlo v_phi variance (up to 9.8e5 (km/s)^2 for one
star), because the frozen Monte Carlo draws parallaxes down to its 0.01 mas floor; linear propagation gives a few
hundred at most. The same difference is in the DR3 gate run (4.47 km/s at the same bin): a property of the frozen
estimator, not of DR4, and it moves the curve near R0 by up to about 4 km/s with the Monte Carlo seed's draws.

### A6. What changed between DR3 and DR4, and why
- **The scale length went to infinity.** Bins: DR4 has the DR3 gate's 40 bins with identical edges plus one new bin
  [34.5, 82.0) of 5 stars at mean R 61.98 kpc, `<v_R^2>` 13,626 (km/s)^2 against 1,262 in the bin before. The
  unweighted fit of ln `<v_R^2>` against R over all bins then has a positive slope (+0.0148 /kpc in own numbers), and the
  script sets h = inf, which drops the dln`<v_R^2>`/dlnR term from every bin.
- **Why the bin exists.** The five stars at 39-82 kpc have spectrophotometric parallaxes 0.014-0.032 mas, halo-like
  kinematics (v_phi -72 to +71 km/s) and pass the disc cut through |z|/R < tan 6 deg and |v_z| < 100 km/s. In DR3 four
  stars lay beyond 34.5 kpc, fewer than the 5-star minimum, so no bin was formed. With DR4 proper motions two enter
  (3420667402287247232, v_z -147.6 -> -86.0; 3426477801549061504, v_z -140.5 -> **-99.975** km/s in the script's own
  astropy frame, inside the cut by 0.025 km/s) and one leaves (3417754894769666304, -79.3 -> -106.8). Their DR4
  counterparts are clean (0.1-0.2 mas, |dG| 0.03-0.04); at 70-80 kpc a change of 0.1 mas/yr is about 35 km/s.
  Elsewhere: 4 stars lost for no DR4 row (R 9.7-12.9 kpc), one star at 13.7 kpc in and one at 13.8 out across the v_z
  cut, and one at 16.0 kpc in (its proper motion changed by 5 mas/yr between releases, counterpart 2.9 mas).
- **The bootstrap mixes the two regimes.** In 86 of 100 resamples h is infinite; in 14 the far bin's resampled
  moment allows a finite h (26 to 574 kpc). The error bars are therefore drawn from a mixture.
- **Size of the effect.** With h fitted only over bins below 34.5 kpc (post hoc, information only): h 21.7 kpc (own
  linear-covariance numbers 21.07), and v_c rises by +0.88 to +4.80 km/s in every bin to 27.5 kpc (mean +1.40):
  8.22 kpc 229.40 -> 230.74; 15.23 216.13 -> 217.53; 20.23 201.87 -> 202.82; 26.91 174.39 -> 176.12. Slope 15-27.5
  (SB1's own) -0.329 +- 0.164. MWB1: every P2 row NOT DIAGNOSTIC on both footings (chi^2 form B 8.14 / 7.11, NFW 6.13;
  V_c(R0) 230.49, V(20) 203.51, slope -0.3110 +- 0.0727). LFL1: LEVEL on both footings (Delta -0.73 / +0.30).
  Random-only variant of the post hoc curve: slopes BOTH EXCLUDED, others NOT DIAGNOSTIC; LFL1 LEVEL.
  **No label changes.** The DR4-versus-DR3 shift of the scored curve (about -1 to -1.5 km/s in most inner bins) is
  mostly this h effect, not the new proper motions.
- Other quantities: per-bin counts changed by one star in five bins (9.5-10, 10.5-11, 11-11.5, 12.5-13: -1; 16-16.5:
  +1); no bin below 34.5 kpc has fewer than 5 stars; no fit fails other than the h fit.

## Part B (after un-blinding, 2026-12-02 after 15:36Z; part A's sha256 553399374c07... is in HASHES_BEFORE_UNBLINDING.txt)

### B1. Byte comparison with the other session's files
Identical, byte for byte (sha256 equal): `sb1_dr4.json` (0233ce0e...) and `sb1_dr4.out` (3a215eb7...) in the SB1 folder;
`frozen/sb1_dr4_mwb1.json`, `frozen/sb1_dr4_mwb1_random_only.json`, `frozen/mwb1_score.out`,
`frozen/mwb1_score_random_only.out`, `frozen/lfl1_score.out`, `frozen/lfl1_score_random_only.out`; every file of
`a2_7_single/` (curve json and out, both measurement files, MWB1 and LFL1 outputs); in `diag_h_fit_lt_34p5/` the curve
json and out, both measurement files, MWB1 and LFL1 outputs (its script copy differs from this folder's in form, an
environment-variable switch instead of a fixed line, with the same effect). The `smf1_build.out` lines equal the
builder's stdout here. No difference to explain: the Monte Carlo and bootstrap use the script's fixed seed and the same
input order.

### B2. `RESULT_MILKY_WAY_2026-12-02.md` (sha256 eec6058f...), statement by statement
Confirmed from this folder's outputs: K4 0.03354 / 0.03513 PASS; 120,309 stars, 12 without counterpart (0.01 %),
120,293 written (119,493 / 800); CSV sha256; script unmodified; disc 33,741 (DR3 33,743); 41 bins; json sha256; SMF1 39
kept (6.25-26.91), 2 dropped; 0 non-finite values in the measurement files; every MWB1 label; every LFL1 number and
label (7.72 / 7.24 / -0.48; 7.01 / 7.24 / +0.23; V20 and Vc(R0) LEVEL); COMMON equals SB1's; the defect's description
(all-bin fit, new [34.5, 82) bin, R 62.0, 5 stars, `<v_R^2>` 13,626, DR3 40 bins and h 21.4, h = inf); the post hoc
h 21.7 and v_c 230.43 / 217.53 / 202.82 with the frozen and DR3 values beside them; its labels and LFL1 numbers
(8.14 / 7.40 / -0.73; 7.11 / 7.40 / +0.30); the random-only labels and chi^2 (27.03 / 26.99 / 26.48); the A2.7 disc
32,244, h inf and labels; 23 counterparts beyond 60 mas, median 0.047 mas, maximum 1,888 mas, 49 with |dG| > 0.5, 0
exact-zero proper motions; A2.6 counts in the DR3 gate's bins; the fetch log's first line reads "Gaia archive login
OK"; DR4LFC1's commit dd7a2499f7 exists (08:32 EST).
Not confirmed (outside what this check can see): that the login was the owner's account; the anonymous queue's
refusals 06:00-09:33 EST; that the defect was found "before any score was read".
Corrections and omissions:
1. "the curve sits about 1 km/s low throughout": the post hoc shift is +0.88 to +2.35 km/s in 38 of the 39 scored
   bins (median about 1.2) and +4.80 at 22.71 kpc (12 stars). "About 1 to 2 km/s, 4.8 in one bin" is closer.
2. Not stated: why the bin appears. One of its five stars (3426477801549061504) passes |v_z| < 100 km/s by
   0.025 km/s (v_z -99.975 in the script's frame); without it there are 4 stars beyond 34.5 kpc, no bin, and the
   post hoc curve. The labels would then be the post hoc ones, which are the same.
3. Not stated: in 86 of 100 bootstrap resamples h is infinite and in 14 finite (26-574 kpc), so the error bars come
   from a mixture; and the frozen Monte Carlo covariance makes the bins at 7.5-9 kpc 1.1-4.4 km/s lower than linear
   propagation, through five stars with parallax S/N about 1.5 (present in DR3 too; not a DR4 effect).
4. Not stated: MWB1's numbers behind NOT DIAGNOSTIC: slope 15-27.5 -0.309 +- 0.072 against form B's band
   -0.157..-0.137 (canonical) / -0.145..-0.126 (alt): d 2.10 / 2.26, below the 3 that the EXCLUDED label needs, and
   1.75 from the fitted NFW's band; vector chi^2 form B 7.72 / 7.01 against the fitted NFW 6.06 over 39 points.
5. Not stated: how many parameters each rival had fitted (section B3).
6. "ESA quotes 1.24 % of DR3 sources without a probable match" is set beside the 0.01 % with no counterpart; the
   like quantity is ESA's 0.12 % of DR3 sources with no row at all (audit DR4MWA R1). By ESA's probable-match test
   (60 mas, dG window, here only |dG| <= 0.35 because the file holds |dG|) 66 rows (0.05 %) fall outside.
7. Not stated: the P2 label is SB1's alone while the decision window is open (to 2027-12-31); audit DR4MWA R6 put
   its wording to the owner.

### B3. Wording check
- Labels printed, verbatim: MWB1 "NOT DIAGNOSTIC" (every row, both footings); random-only variant "BOTH EXCLUDED" on
  P2_slope_15_22 and P2_slope_15_27.5; LFL1 "LEVEL" (vector, P2_Vc_R0, P2_V20, both footings, all variants). The
  result file quotes them correctly.
- "Self-built only" (LFL1 criteria line 67) and "not independent of the theory's author" (decision 2026-11-25): in the
  result's opening lines and after the label table ("Self-built only."), and the file says the scorer does not print
  it; the table's LFL1 cells do not carry it themselves.
- "cannot come out for form B": appears only as the corrected sentence, with DR4LFC1 cited. Clean.
- Parameters fitted: missing. As registered: form B has none fitted to any rotation curve (the baryon scale s is
  minimised inside the sealed census band); the predicted halo has none fitted to a curve but takes the best of four
  preset masses (LFL1 section 1), with s likewise; the sealed rival NFW has two parameters (M200, c) fitted to the DR3
  curve of Ou+24, not to DR4. The LFL1 row heading "form B vs LambdaCDM" names one construction (one concentration
  relation, one contraction recipe, four masses; LFL1 section 4); "the halo predicted in advance" is the registered name.
- No sentence calls NOT DIAGNOSTIC or LEVEL a win or a loss; kappa = 1/2 FITTED and footings never pooled are stated.

## Files
`BLIND_RERUN.md`; `HASHES_BEFORE_UNBLINDING.txt`; own scripts `mwv1_input_checks.py`, `mwv1_independent_curve.py`,
`mwv1_far_bin_and_cov.py`, `mwv1_mwb1_detail.py`, `mwv1_script_frame_and_bootstrap_h.py` (imports a scratch copy of
`sb1_curve_a2.py` named `sbc`) and their `.out`; copies of the re-run's text outputs `mwv1_rerun_*.out` and
`mwv1_posthoc_h_*.out`. The re-run's JSON files stayed in a scratch folder outside the repository; their hashes are
listed. Not done: the random-only variant of the A2.7 file was built but not scored; the cause of the [8.5, 9.0)
difference was assumed the same as the two bins listed, not checked star by star.
