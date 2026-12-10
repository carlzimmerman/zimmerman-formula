# CLU1 FROZEN CRITERIA: the clue ledger (signed residuals, not gate words)

Opened on Carl's words in chat 2026-12-09, "Yes, start it", answering whether to start a clue-ledger lane ("we really
should get the small clues to get a better theory"). Committed alone, before any CLU1 script or CLU1 number.
Information only: **adopts nothing, changes no gate word** (record 10 PASSES / 5 FAILS / 2 NOT DECIDED on each footing).
kappa = 1/2 and 5.41 are FITTED. Canonical a0 9.3603e-11 and alt a0 1.1312e-10 m s^-2 are never pooled. No web fetch.
Light compute only (heavy lanes are live).

What was read before this file: the committed RESULT / json files listed in section 1 (their published numbers), to
learn what each row stores. No CLU1 correlation, table or statistic has been computed.

## 0. Sign convention

Residual = data minus prediction, in dex where the row's quantity is an acceleration, a mass or a shear amplitude
(log10 data/prediction). Positive = the data exceed form B (the prediction falls short). Rows in their own unit keep
it beside the dex column (wide binaries: gamma; globulars: sigma in km/s; Solar System: the bound ratio).

## 1. Rows and sources (committed files only; nothing recomputed that the record already stores)

Per-object rows (each footing):
- **SPARC-R5** (153 objects): LAW2 `law2_core.build()` group SPARC (LCU1's objects, last three points, M/L 0.5 / 0.7).
- **SPARC-G10a** (175 galaxies, Q2 only): the G10a grader (QX8 `load_sparc`, KLP2 statistic as SOC1 executes it), per
  galaxy weighted mean residual, two variants: (a) at the grader's own best-fit Upsilon, (b) at fixed Upsilon 0.5 (disc),
  0.7 (bulge).
- **HUD** (105): RAW10 `raw10_table.csv` Delta, features from LAW2 build (Mstar, Mgas, r_h, inclination from q).
- **AGC 114905** (1): LAW2 build (RAW_CUBE C+D central) and RAW_CUBE's frozen -0.837 / -0.876 beside it.
- **FRIDA** (18), **COMA** (22), **TDG** (12), **MCQ** (36): HLD1 `hld1_core.build(foot)` rows (D, sig, y, nu, r_kpc
  and the features lmb, lms, fg, lrh, lsig, lsigs, lgk, lq). FRIDA_REC is not used (duplicate objects).

Family-level rows (one value per family / radius group; the record stores no per-object residual):
- **G10d** X-ray ellipticals, 7 systems, 2-8 R_e: +0.210 / +0.189 dex (Kroupa) (FREEZE.md, RTG10); stars-only
  information +0.084 / +0.142 (EIM1) beside it.
- **G10b** FG1 Upsilon tilt +0.170 / +0.090 (descriptive only; a tilt, not a level: no feature value, excluded from Q1).
- **G11a lensing**, five radius groups, FBR1 audit CENTRAL (processed B21) and RAW11 CENTRAL (raw KiDS), each footing.
  The 1.3-2.7 Mpc group is flagged MODEL-TERM (set by the neighbour term a1; RAW11 D7) and is excluded from Q1's
  family statistic, shown beside.
- **G13a cluster outer shear**: ZN4 Z +4.41 / +4.07 (MUT2 erratum E1 restates it), level ~ +0.10 dex (the 0.25-0.27
  relative shortfall in MUT2 erratum E1); RAW13 +1.32 / +1.14 Z NOT EVALUABLE beside.
- **Wide binaries**: RAW2 raw-DR4 gamma-hat 1.0683 / 1.0757 (sigma_b 0.0339 / 0.0333) against form B's 1 + 8.1e-6
  (G2 row) and the bare law's anchor 1.1614 / 1.1917; registered DR4 1.1375 / 1.1575 beside.
- **Globulars**: PAL1 Pal 4 R-S (form B 1.233 / 1.239 km/s, observed 0.88 +- 0.185), NGC 2419 (5.43 / 5.51 vs 4.77 +-
  0.48), Pal 14 (0.867 vs 0.71, NOT EVALUABLE (TIDES), shown, excluded). Dex = 2 log10(sigma_obs / sigma_pred).
- **Milky Way**: G12 (LEVEL pass, chi2 7.72 / 7.01): residual 0 within errors, sign undefined; G16 / PSR1 (HALO
  PREFERRED; the law's vertical pull too strong): sign negative, no dex value (excluded from Q1 numerics, counted in the
  sign test).
- **Solar System** G1 / G3: residual consistent with 0 (bounds); sign undefined, excluded from tests, shown.

Side-by-side columns: **MUT1/MUT2 best valid member (11/4/2 after the Astra erratum 1e78b453d8)**: the record shows it
reproduces form B on every galaxy, lensing and cluster row (MUT2 REPORT: HUD -0.647, G11a +0.142; erratum E1: G13a =
ZN4) and differs only at the wide-binary bins (screen edge ~12 kAU). Its column is form B's value with that statement,
and its own G2 reading at the binaries. **LCDM**: LAW2 `law2_rival.json` family medians (R1-R4 x NFW/DC14 range) for
HUD, FRIDA, SPARC; LFX1 words for G10b, G10d, G11a, G13a. No per-object LCDM values are computed here.

## 2. Common features (defined before any number)

F1 log y = log10(g_bar / a0) at the measured radius. F2 gas fraction f_g = M_gas / M_b (gas-free systems 0; clusters:
hot gas fraction of baryons 0.85; lensing lenses: 0.15). F3 log Sigma_* at r_h (M_sun pc^-2). F4 log M_b. F5 log M_*.
F6 log R (measured radius, kpc). F7 log R / r_h. F8 log(H0 t_dyn), t_dyn = R / sqrt(g_obs R), H0 = 5.79 a0 / c
(canonical, LAW2's V9): the equilibrium proxy (larger = fewer dynamical times since formation = less relaxed).
F9 inclination (deg). F10 distance (Mpc, where on record). Categorical (descriptive): formation type (tidal dwarf, HUD,
LSB disc / dwarf irregular, HSB disc, elliptical, globular, cluster, group/lensing, binary, Solar System), youth class
(TDG = 1; HUD / FRIDA / MCQ gas-rich dwarfs = 2; SPARC discs = 3; ellipticals, globulars, clusters, binaries = 4 old),
data source (raw / catalogue), environment (field / group / cluster / MW halo).
Family-level rows take representative feature values stated in the script (one line each, with source), fixed before
the residuals are joined.

## 3. Tests (number stated up front: 34 per footing, 68 in all)

Spearman rho with bootstrap 95 % CIs (2,000 resamples, seed 20261209); partial Spearman = Pearson of rank residuals
after linear regression of the ranks on the controls.

**Q1 (16 per footing).**
- Q1a: family-level Spearman (one point per family: median residual vs median feature) for F1, F2, F3, F4, F6, F8,
  youth class, and F9 is not used (8 tests: F1, F2, F3, F4, F5, F6, F8, youth).
- Q1b: the one pre-declared pair: residual on F2 and F8 jointly (OLS on family points; F-test p) (1 test).
- Q1c: per-object, all galaxy families pooled within a footing, partial Spearman controlling F1 and F4, for F2, F3, F6,
  F7, F8, F9 (6 tests).
- Q1d: cross-family sign test: do families with f_g >= 0.5 have negative residuals and families with f_g < 0.5
  positive? Binomial on concordant signs, families with defined sign only (1 test).
**Q2 (18 per footing).**
- SPARC-G10a per-galaxy residual, variants (a) and (b), partial Spearman controlling F1 (per-galaxy median log y),
  for F2, F3, F4, F6, F9, F10 (12 tests).
- HUD per-object partial Spearman controlling F1, for F2, F3, F4, F6, F9, F10 (6 tests).
**Q3 (no significance test):** each clue is assigned to its data (survey, instrument), its systematics (M/L,
inclination, distance, enclosed gas, neighbour term, processing) and the model element it touches; two clues are the
SAME CLUE if they share the objects or the dominant systematic; a residual-on-residual Spearman is reported where two
rows share objects (SOC1 hold-out vs HUD: none share).

Multiple comparisons: Holm-Bonferroni over the 34 tests of each footing at family-wise 0.05; Benjamini-Hochberg q
printed beside. A clue is **SIGNIFICANT** if it survives Holm on both footings, **SUGGESTIVE** if p < 0.05 unadjusted on
both, **NOISE** otherwise. Family-level Q1 with ~12 points has little power; that is stated, not hidden.

Clue ranking: by |effect| in dex times its significance class, then by the number of independent data sets it rests on.
Each ranked clue carries size, significance, rows, its most likely mundane explanation from the record, and what it
would imply for a better theory.

## 4. Controls (the run exits 1 if any fails; MUTATE must fail)

- **K0, known answers (exact to 1e-9 relative or the record's printed digits):** SOC1 K0 G10a rms 0.054087 / 0.053718
  (algebraic grader); RAW10 HUD median -0.5066 / -0.5449; LAW2 law AGC 114905 -0.99566 / -1.03331, FRIDA -0.34642 /
  -0.38381, SPARC-R5 -0.00290 / -0.03995 (law2_rival.json); HLD1 hold-out set medians as stored in
  `hld1_main.json` / `hld1_controls.json` (whatever key holds them; named in the script).
- **K1, planted driver:** replace every per-object residual by 0.15 x z(F3) + Gaussian noise with the observed per-family
  rms; the pipeline must rank F3 first in Q1c and flag it SIGNIFICANT after Holm.
- **K2, shuffled-feature null:** 200 within-footing shuffles of the per-object feature rows; the fraction of shuffles
  with any Holm-significant Q1c / Q2 test must be <= 0.10.
- **MUTATE:** the HUD residual signs flipped; K0 must FAIL (exit 1).
- **Lean:** a certificate of the bookkeeping (test count 34 per footing, Holm order and the count of survivors, the sign
  test tally, the unchanged 10/5/2) exits 0; a mutant with one wrong count exits 1.

## 5. By-hand guess (before any number)

Q1: no single feature orders the misses across families with the right signs. Gas fraction orders the galaxy families
(gas-rich low) but the hot-gas-rich clusters sit high, so F2 fails cross-family; scale (F6) or the equilibrium proxy
(F8) orders them best (small, fast systems low; large, slow outskirts high) but is not significant with ~12 family
points. Q2: within SPARC at fixed Upsilon the residual falls with gas fraction (SUGGESTIVE to SIGNIFICANT), muted at the
grader's own Upsilon; within the HUDs the residual tracks inclination (projection) more than gas. Q3: HUD, AGC 114905,
FRIDA, TDG and SOC1's gas clue are one clue; G11a and G13a share the model's outer mass budget and count as one-and-a-half;
the binaries are independent. The top clue will be gas-rich low-y discs, then outer lensing / cluster excess, then the
binaries between Newton and the law.

## 6. Done

`RESULT.md` with the master table `clu1_master.csv`, the ranked clue list, Q1-Q3 answers per footing, controls, Lean.
Words: per question, SIGNIFICANT / SUGGESTIVE / NOISE per test; Q1 answer ONE DRIVER / NO SHARED DRIVER.
