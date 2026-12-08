# KLG1 frozen criteria: G11a around host-free lenses on the KiDS-Legacy shear catalogue, with the record's own estimator

- **Status: FROZEN on commit (committed alone, before any KLG1 script, stack or number, and before the new catalogue is
  downloaded).** Written 2026-12-08 21:58 UTC.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled: canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2. Rule 6 and P9
  stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. Adopts nothing; changes no gate
  word; G11a's frozen word on B21's sample is unchanged whatever this lane reads.
- **Carl's words**, both typed in the coordinating chat on 2026-12-08: "yes GO" (in reply to a one-sentence description
  of this lane that said it would need his GO for the download) and "launch with opus subagents".
- **Scope of the GO:** one public file, fetched anonymously, with no account created and no terms accepted on Carl's
  behalf: `KiDS_Legacy_NS_unblind_final.fits.gz` (7,179,531,549 bytes gzipped; 40,894,394 gold sources; one FITS table
  for 1347 tiles), from the survey site's DR5 "legacy_wl" page (server Last-Modified 2026-03-02). The companion
  data-release tarball is not needed and is not fetched. Nothing else is fetched.
  The survey asks papers that use these data to carry its acknowledgement statement and citations; any write-up of this
  lane must do so. The catalogue's own readme (6,245 bytes, column list) was read on 2026-12-08 to write section 4.
- **PRX1 section 6 does not cover this lane.** PRX1 names survey-team ESD profiles as G11a's deciding data. This lane's
  profile is the record's own measurement on a post hoc sample, so its word is information for Carl's decision only.

## 1. The question

Does form B pass G11a around the record's host-free lenses (HF230) when the shear comes from KiDS-Legacy, measured with
the record's own estimator and graded exactly as HFG1 graded KiDS-1000?

- HFG1 (`closure_2026_12_04/HFG1_host_free_g11a_own_errors/`, criteria origin a002f8b038) read on KiDS-1000:
  canonical FAILS (innermost group +0.109 dex, 2.6 sigma; chi^2 82.999 / 48, p 0.0013); alt FAILS, FRAGILE (chi^2
  79.735 / 48, p 0.0027; F1 reads PASSES). The 0.5-1.1 and 1.3-2.7 Mpc groups passed on both footings.
- This lane asks whether that reading holds with re-measured shapes and redshifts.

## 2. What is blind and what is not

**Fixed before any Legacy shear is read:** the lens set, the model and its corners, the data form, the covariance form,
the grade rule, the words, every control line, and the code (committed, and passing K0, before the download).

**Not blind:**
- The lane knows KiDS-1000's answer on the same lenses (HFG1, KSY1, ISO1, KRR1, FBR1).
- The host-free sample was chosen after B21's sample failed G11a. It is a post hoc sample.
- Over KiDS-1000's footprint most Legacy sources are the same galaxies. Agreement with HFG1 is the expected outcome.

## 3. Samples

Lenses: `real_research/data/lensing_rar/lr_lenses.npz` (181,477 W10 lenses, KiDS DR4 bright sample). Sets:
`closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/hostfree.npz`, key `dmin`, unchanged.

| row | set | lenses | role |
|---|---|---|---|
| **PRIMARY** | HF230, dmin >= 230 | 40,667 | graded; neighbour counts `closure_2026_11_19/SLS1_second_law_lensing_search/sls1_nb.npz` |
| secondary | HF345, dmin >= 345 | 26,826 | information only, as in HFG1; counts `real_research/data/lensing_rar/hfg1_nb/hfg1_nb_HF345.npz` |
| secondary | HF460, dmin >= 460 | 19,347 | information only, as in HFG1; counts `.../hfg1_nb_HF460.npz` |
| W10 | all | 181,477 | kappa_b anchor and information |
| NEW-AREA | lenses outside KiDS-1000's footprint | none | **NOT RUN** |

- **Coverage.** All 40,667 HF230 lenses are kept; none is dropped by hand. A lens with no Legacy source inside 3 Mpc
  carries zero weight. The number of zero-weight HF230 lenses is reported. If it is above 2 % of HF230 (813 lenses),
  the word is NOT EVALUABLE.
- **NEW-AREA is NOT RUN.** No bright lens sample exists for the area Legacy adds, in the record or as a public product.
  This removes the only fully independent row.

## 4. Measurement: the record's own estimator, unchanged

The estimator is KSY1's staging loop, `closure_2026_12_03/KSY1_kids_outer_systematics/ksy1_stage.py` (lines 40-101),
itself CFG116's per-lens loop of the June KiDS estimator. As that code does it:

- **Sources:** every row of the catalogue (both files are already gold selections; no further cut). Columns RAJ2000,
  DECJ2000, e1, e2, weight, Z_B. On Legacy: e1, e2 are c-corrected, recalibrated lensfit ellipticities with no
  multiplicative correction; weight is the final source weight (shear and gold weights combined); Z_B is the 10-band
  BPZ peak. TOMOBIN, THELI_NAME and PATCH are present and not used.
- **Pairs:** sources within theta_max = 3 (1 + z_l) / chi_l (3 Mpc physical), behind the lens by Z_B > z_l + 0.2,
  at least 5 sources before and after the cut.
- **Shear:** e_t = -(e1 cos 2 phi - e2 sin 2 phi), e_x = e1 sin 2 phi + e2 cos 2 phi.
- **Sigma_crit:** from point Z_B; flat Omega_m 0.3, H0 70; comoving distance by trapezoid; Sigma_crit^-1 clipped at 0.
- **Weights and ESD:** w_ls = w Sigma_crit^-2; ESD = sum(w_ls e_t Sigma_crit) / sum(w_ls), in Msun/pc^2.
- **Bins:** 15 log bins in physical R, 0.03-3 Mpc; B21's four stellar-mass bins (logM edges 8.5, 10.3, 10.6, 10.8, 11.0).
- **No multiplicative-bias correction, no boost correction**, as in the original.
- **Randoms:** one per lens, built exactly as KSY1 built them (a source position drawn with seed 20261203, carrying the
  lens's z and chi). Used only for the additive fragility row (section 5). They are not a null.
- **Patches:** agentK's 50-patch RA-quantile split of the lenses, identical to `cfg96_stack.npz`'s.

The only change allowed to the staging script is the input file name and decompression. Any other change is a
departure, committed alone before the number it touches.

**Amplitude (HFG1's own form):** D_S = kappa_b x ESD_rec,S, with kappa_b the mean of B21 / ESD_rec,W10 over 0.08-0.45 Mpc
per mass bin. **kappa_b is recomputed on the Legacy W10 profile**, exactly as HFG1 computed it on KiDS-1000 (same
lenses, same radii, same anchor to B21). Why: it absorbs any radius-independent calibration difference between the
two catalogues, including Legacy's missing multiplicative correction, so the lane reads the profile's shape only.
HFG1's KiDS-1000 values (1.1347, 1.1408, 0.8233, 0.8558) carried over give an information row.

## 5. Covariance, model and grade

**Primary covariance (HFG1's own form):** C_S = Corr_B21 (x) sigma_S sigma_S^T. Corr_B21 is B21's 60 x 60
correlation matrix (KRR1's COV via ISO1's build). sigma_S = kappa_b sigma_jk(ESD_rec,S), the 50-patch leave-one-out
jackknife sigma measured on Legacy, with the (n - 1) / n factor.

**Fragility forms, exactly as HFG1's:**
- F1: the additive form D_S = B21 + kappa_b (ESD_rec,S - ESD_rec,W10), with C_S. This lane builds it with and without
  the KSY1 randoms subtracted from both profiles, and both are fragility rows.
- F2: the primary D_S with the per-group jackknife covariance, Hartlap factor (50 - n_g - 2) / 49; chi^2 stays on C_S.

**Model:** ISO1's `build(nb_path, mask)` per set, k = 3; corners from `corner_set("B", f, 3, "R6{v}X")` with CENTRAL
variant c, and variants m and p as fragility checks (`hfg1.py` lines 61-76).

**Grade (KRR1's, HFG1's `grade()`, `hfg1.py` lines 79-88, verbatim):** a group passes if |A - 1| <= 2 sigma, where A is
the GLS amplitude of the model against the data on that group's sub-covariance. The chi^2 over the 48 graded points
passes at p >= 0.01.
- PASSES if CENTRAL passes.
- Else NOT DECIDED if FAVOURABLE passes.
- Else FAILS.

**Primary word, per footing:** G11a on HF230 with the own covariance: **PASSES / NOT DECIDED / FAILS AROUND HOST-FREE
LENSES ON THE NEW SHEAR**. It is marked FRAGILE if variant m or p, or F1 (either randoms setting) or F2, gives a
different word. Each failing group and the chi^2 are named. Any failed control of section 6, or more than 2 % zero-weight
lenses, makes it **NOT EVALUABLE**, with the would-be words printed beside.

HF345 and HF460 get their own words as information.

**LCDM beside (information row).** LFX1's LCDM G11a chain,
`closure_2026_12_08/LFX1_like_for_like_fail_ledger/lfx1_g11a.py` (L0: Moster 2013 + Duffy 2008, NFW cut at R200c;
variants L1-L6), on HF230: neighbour counts `sls1_nb.npz`, data and covariance this lane's. It runs FIRST on the
KiDS-1000 profile, before the download, to fix the reference number, and then on Legacy. If the script cannot take
HF230 without changing its physics, the row reads NOT RUN and a departure says why.

## 6. Controls

| control | line |
|---|---|
| **K0 reproduction (before download)** | The new staging path run on `real_research/data/lensing_rar/KiDS_DR4.1_SOM_gold_WL_cat.fits` reproduces `ksy1_perlens_R.npz` (WGt, WGx, WW, NN, WR, the R* random keys, patch, rpatch) to 1e-12 relative over nonzero cells, with identical zero patterns. The grading path on those sums reproduces HFG1's HF230 CENTRAL chi^2 to 1e-9 relative: 82.99931581608021 (canonical), 79.73507866378375 (alt) (`hfg1.json` WA). Why 1e-12: the loop is deterministic and single-threaded; KSY1's K1 matched CFG110's sums to 0.0e+00, and HFG1 reproduced KSY1 to 0. If K0 fails, the download does not start. |
| **K1 calibration twin** | 400 vectors = HF230's CENTRAL model + Gaussian noise from the Legacy C_HF230 (seed 20261208), per footing. The grade passes in >= 70 %. Low power, as HFG1 D3 found (expected about 0.78). |
| **K1 bite twin** | The same draws with the model multiplied by 10^0.185 at the 0.5-1.1 Mpc points. The grade FAILS in >= 90 %. |
| **K2 half-split null** | HF230 split into two random halves (seed 20261208), each graded with HF230's model. Their 0.5-1.1 Mpc log A agree within 3 sigma (jackknife of the difference). |
| **K3 cross-shear null** | The e_x profile of HF230 on Legacy, in the primary data form and C_S: chi^2 over the 48 graded points against zero, p >= 0.01. If it fails, the word is NOT EVALUABLE. |
| **Second route on sigma** | Patch bootstrap (500 resamples, seed 20261208). The median ratio to the jackknife sigma over HF230's 0.5-1.1 and 1.3-2.7 Mpc points lies in [0.80, 1.25]. |
| **MUTATE** | HFG1's bite: W10's 0.185 dex gap planted at 0.5-1.1 Mpc in the measured Legacy profile (data multiplied by 10^-0.185 there). The grade must read FAILS on both footings. Written to its own outputs, `klg1_MUTATE.out` / `.json`. |
| **Lean certificate** | `KLG1.lean` encodes the reported numbers (each group's A and sigma, chi^2 and p, per footing and variant) and the word rule of section 5, and checks that the printed words follow: exit 0. `KLG1_MUTATE.lean` has one number or word flipped and must fail: exit 1. |
| **Arrival check** | Before any number is read from it, a short file committed alone states the downloaded file's size and sha256, its row count, and the column names and units, against section 4. Any departure is listed there. |

## 7. Order of work

1. This file committed alone.
2. Code (staging and grading scripts) committed before any run.
3. K0 on KiDS-1000, and the LCDM reference row on the KiDS-1000 HF230 profile. Outputs committed.
4. Download of the one file, under Carl's GO. Arrival check committed alone.
5. One stack on Legacy: one process, nice 17, BLAS threads 1, checkpointed, resumes after SIGTERM. For scale, KSY1's
   stage on DR4.1 (21.3 million sources, 362,954 objects) took 265 s (`run_ksy1_stage.txt`). Legacy has about twice
   the sources. HFG1's grading took 344 s.
6. One grade. Controls first, then the words.
7. Departures, each committed alone before the number it touches.
8. No re-run with changed lens lists, bins, radius groups, thresholds, columns or corrections after the read. A re-run
   after a code error is a named departure and keeps every frozen choice.
9. An independent Opus review reads the scripts against this file. Its findings are departures.

## 8. Limits, stated plainly

1. **Partial independence.** The lenses are the same as HFG1's. Over KiDS-1000's footprint most Legacy sources are the
   same galaxies with re-measured shapes and redshifts, so shape noise and sample variance are largely shared.
   Agreement with HFG1 is the expected outcome whatever gravity does. The NEW-AREA row, the only fully independent one,
   is NOT RUN.
2. **Post hoc sample.** HF230 was chosen after B21's sample failed. It is a selection on projected environment (HFG1
   RESULT item 3). Its agreement beyond 1.3 Mpc rests mostly on the convention for the neighbour term a1.
3. **Shape only.** kappa_b anchors each mass bin to B21's inner amplitude. The lane tests the outer profile against the
   inner, not the absolute level.
4. **Calibration.** Legacy's multiplicative bias differs by tomographic bin. The anchor removes only its
   radius-independent part. Legacy's sources also run to higher Z_B than KiDS-1000's, so the source mix behind each
   lens, and any redshift-dependent bias, change with radius and lens redshift in ways the anchor does not remove.
5. **A known additive systematic.** The record's source-position randoms on KiDS-1000 already show
   +1.03 +- 0.12 Msun/pc^2 (+8.4 sigma) at 0.5-1.1 Mpc (`closure_2026_12_03/KSY1_kids_outer_systematics/ksy1.out`
   line 36). So this estimator carries an additive large-radius systematic, and the random-subtracted additive row
   matters.
6. **Not the deciding data.** PRX1 section 6 does not cover this lane. A pass here is information for Carl's decision
   and does not by itself change G11a's word, on B21's sample or on any other.

## 9. For Carl: LTP1's sealed late-type test

LTP1 (`closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md`, section 5) lists KiDS-Legacy as a candidate
and counts a dataset only if LTP1's pipeline was not run on it before that prediction's commit (2026-11-19). KLG1 runs
after that commit, makes no split by galaxy type, and does not compute LTP1's late-type level, so it does not run
LTP1's pipeline. LTP1's sealed test still needs a larger lens sample than Legacy offers here: about 12 times KiDS DR4's
late-type host-free weight, and Legacy adds no lenses.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
