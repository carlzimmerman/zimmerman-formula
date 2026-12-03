# DR4CP1 result: does the rise of the excess with separation survive in pairs with no contamination?

**POST HOC. Information only. No weight for any registered label in either direction.** Both samples had been looked at by
earlier lanes. The registered DR4 wide-binary labels and DR4CS1's registered word stay UNDECIDED on both footings. Statistical
errors only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Nothing is adopted. Nothing here says
data confirm, support, rule out or close anything.
Criteria: `FROZEN_CRITERIA.md`, committed alone first (096d339c90). Code and outputs: 68b52ef6d6. Departures D-CP1-00, D-CP1-01.

## The words

- **Canonical footing: NO WORD (twin failed); the rule alone gives UNDECIDED.**
- **Alt footing: NO WORD (twin failed); the rule alone gives UNDECIDED.**
- The Newton twin (TWn) and the mutated-cell twin (TWm) failed: when the cells' contamination does not vary (Newton or
  gravity-only skies) the ladder's slope is not identified and the fit runs away in 14-19 of 100 skies (D-CP1-01). The
  boost-plus-companions twin (TWb) and the companions-only twin (TWc) passed.

## Power (100 mock skies per scenario, both samples, joint fit, analysed exactly as the data)

| scenario | RISE SURVIVES | NO RISE (can / alt) | UNDECIDED (can / alt) | mean R0 (SD) | mean s |
|---|---|---|---|---|---|
| TP6 canonical boost + RUWE-linked companions (TWb) | **18 / 100** | 0 / 0 | 82 / 82 | +0.032 (0.019) | +0.37 |
| companions alone (TWc) | **2 / 100** (0 of first 20) | 5 / 14 | 93 / 84 | +0.006 (0.018) | +0.40 |
| Newton (TWn) | 3 / 100 | 67 / 71 | 30 / 26 | median +0.001 | median -0.25 |
| TP6 canonical alone (TWt, information) | 54 / 100 | 0 / 1 | 46 / 45 | median +0.028 | median +0.31 |

**A true TP6-size boost under DR4OF1's companion population is recovered as RISE SURVIVES in only 18 of 100 skies. This test
cannot decide whether a TP6-size boost is present.** The extrapolation to zero contamination costs too much: sigma(R0) is about
0.02 against a TP6-size rise of 0.027 / 0.033. Companions alone do not fake the word (2 of 100).

## Contamination ladder (R = R0 + s L over 9 RUWE x fainter-G cells per sample; effective-variance fit)

| fit | R0 | s | chi2 / dof |
|---|---|---|---|
| **joint U + V (headline)** | **+0.0167 +- 0.0211** (raw 0.0171; errors x 1.23) | **+1.18 +- 0.38** | 24.4 / 16 |
| U alone (250 pc) | +0.004 +- 0.023 | +0.78 +- 0.53 | 9.0 / 7 |
| V alone (250-500 pc) | +0.062 +- 0.023 | +0.93 +- 0.35 | 8.1 / 7 |
| joint, slope per sample | +0.021 +- 0.017 | U +0.53 +- 0.42, V +1.40 +- 0.41 | 20.5 / 15 |

Distances of the joint R0: **+0.79 sigma from zero; -0.47 (canonical) / -0.75 (alt) sigma from the TP6-size rise (+0.0266 /
+0.0325 in this statistic); -3.4 / -4.4 sigma from the bare law's rise (+0.089 / +0.110).** No cell has a standardized residual
of 3 or more. Second path (coarse two-bin statistic, own vtilde in SI, own bootstrap refits): R0 +0.018 +- 0.020, s +1.25 +-
0.36, 0.07 main sigma from the main path: PASS.

Cell levels L run from -0.034 (U, cleanest RUWE, brightest) to +0.145 (V, top RUWE, middle G); rises from -0.028 to +0.249
(V top RUWE, faintest). The data slope (+1.2) is about three times the slope DR4OF1's companion population gives in the mocks
(+0.4): in the data, the rise grows faster with contamination than that companion model makes it.

## Clean set (cleanest RUWE third AND brightest G third AND > 4 arcsec AND Q2 not over-luminous; no word)

| sample | pairs | bins | close level L | rise | TP6 amplitude (free offset), can / alt |
|---|---|---|---|---|---|
| U | 1,676 | 12 | -0.058 +- 0.026 | +0.050 +- 0.037 | 1.29 +- 0.91 / 0.97 +- 0.72 |
| V | 1,885 | 9 (none below 1 kAU) | +0.030 +- 0.063 | -0.009 +- 0.066 | 0.89 +- 0.96 / 0.67 +- 0.76 |
| **combined** | | | | **+0.036 +- 0.032** | **1.10 +- 0.66 / 0.83 +- 0.52** |

Combined rise: +1.1 sigma from zero, +0.2 (canonical) / 0.0 (alt) sigma from the TP6-size rise of the clean pairs (+0.029 /
+0.036), -1.8 / -2.4 sigma from the bare law's (+0.093 / +0.115). The samples agree (z -0.77). Q3 (motion change) and Q4 (VET1
flags) are not used for either sample (no per-star values on disk for U; the shell's Q3 was not built).

## In plain words

Does a rise survive in clean pairs? The best estimate at zero contamination is +0.017 +- 0.021 (ladder) and +0.036 +- 0.032
(clean set): both sit between zero and the slight-boost size, within about one sigma of each, and well below the bare law
(3.4-4.4 sigma for the ladder). Most of the measured rise travels with contamination: cells with a higher close-pair level rise
more (slope +1.2 +- 0.4), and the high-RUWE, faint cells carry rises of +0.09 to +0.25. Could this test have seen a slight
boost? Not reliably: with a TP6-size boost planted under a realistic companion population it printed "rise survives" in only
18 of 100 mock skies, and two of its twins failed because the line fit is undefined when contamination does not vary. So the
test can say that what survives at zero contamination is smaller than the bare law's rise; it cannot tell a slight boost from
no rise.

## Caveats (all)

- NO WORD by the frozen rule (TWn, TWm failed). The ladder is unreliable on any sky without a spread in contamination; the
  data do have one and the fit converged, but the outlier check caught a +5 sigma mutated cell only 55-59 times in 100 even on
  skies with a spread.
- L measures contamination only as far as it raises the close pool. A contaminant that acts mainly at wide separation can raise
  R at L = 0. V has no R_chance cut outside 2-30 kAU (D-UX1-01); its close pairs are 0.6-8 arcsec apart.
- The companion mock is one model (DR4OF1's term (d): RUWE-linked, 0.100 km/s per axis, mu 0.26); it does not track faintness,
  and the data's slope is steeper than it gives. The planted boost is TP6 canonical only; the alt word uses the same skies.
- The 18 cells share mock skies; the line in L is assumed straight. Errors inflated by sqrt(chi2/dof) = 1.23 for the joint fit.
- The clean set of V holds no pair below 1 kAU (> 4 arcsec at 250-500 pc), so its close level rests on 238 pairs at 1-2 kAU.
- Cuts 12 (NSS) and 15 not applied; cut 13 by the extract fallback (as DR4SX1 / DR4UX1). Statistical errors only.

## Files

`FROZEN_CRITERIA.md` (096d339c90); `DEPARTURES.md`, `cp1_common.py`, `cp1_precount.py/.out/.json`, `cp1_skies.py`,
`cp1_run.py`, `cp1_results.out/.json`, `cp1_info.py/.out/.json`, `cp1_check.py/.out/.json` (68b52ef6d6); this file. Skies and
per-pair mock arrays are in the session scratch, not in git. Compute: skies 4 workers about 25 s each (about 2 GB per worker);
run 22 s; second path under a minute.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. No registered label changes.
