# LCT1 frozen criteria: eight tests said to split the law from LCDM, mapped against the record; the open ones run

Committed alone, before MAP.md, before any Part B script and before any Part B number. **Not blind**: before writing
this file I read LCG1's TABLE.md and RESULT.md, the Gaia DR4 verdict page, RTS1's specification, AZT1, L189Z1, KZD1,
OCR1, MWD1, the release-day Milky Way result, scorecard rows 26 and 34-38, XF1, HSG2, AF1's README and stage-2 output,
PD1's and QX8's grader code and README, and CFG393's README. Everything in Part B is POST HOC (the record has looked at
SPARC many times) and information only: it changes no row word and no gate word, relabels nothing and adopts nothing.

kappa = 1/2 and the share 5.41 FITTED. Footings never pooled (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2).
Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a particle; cold dark matter is
LCDM's own. Nothing here says the data favour either side.

The owner pasted a third-party list of eight tests: (1) a0 and the BTFR zero point at z about 1-3; (2) the Milky Way
disc's vertical force K_z with Gaia DR4; (3) the slope of the Milky Way's outer rotation curve with Gaia DR4; (4) the
external-field effect, satellite against isolated dwarfs; (5) tidal dwarf galaxies; (6) correlations of RAR residuals
with galaxy properties; (7) bar pattern speeds and dynamical friction; (8) weak lensing to 1 Mpc around isolated
galaxies.

## Part A: the map (MAP.md)

For each test, three columns.

**(i) What the record holds.** Lanes, frozen words and deciding numbers, each with a `path:line` and a verbatim excerpt
of at most 20 words read at the pinned commit **4b78b6fcd1** (`git rev-parse origin/main` at the start of this lane,
4b78b6fcd1abca742381d5aecd92af6fed4f8302). A Markdown pipe inside an excerpt is written `\|`.

**(ii) What each side predicts.** Given for: the bare law (a0 = kappa c sqrt(G rho_Lambda), an external-field effect,
no cold component); form B as adopted (RTS1: the law inside R_3 by rules 4 and 6, the reference layout beyond R_3 and
in hot systems by rule 5, the screen below about 25 pc, a0 constant); LCDM. Where form B and the bare law differ, both
are written and named. Every cell tagged one of:
- PREDICTION (nothing fitted to the test's own data beyond the global fits each side carries: LCDM's six numbers; form
  B's kappa and 5.41);
- FIT (n parameters, fitted to which data);
- BY DEFINITION;
- FROM THE LITERATURE (PROVISIONAL): a published statement of a side's prediction, not computed here.
No new LCDM number is computed with LCDM-calibrated machinery; LCDM cells quote the record or the literature.

**(iii) Status**, one of four words:
- **DONE** (with the record's word);
- **DONE BUT NOT DIAGNOSTIC** (with why: the two sides' predictions overlap inside the errors, or the record's own
  forecast says no statistic can separate them);
- **OPEN AND RUNNABLE ON DISK** (the data needed are in the repository and the record has not graded this question
  with a frozen word on them);
- **OPEN, NEEDS DATA NOT ON DISK** (what data, from where; fetching is the owner's GO, not this lane's).
A test may carry two words for two parts (for example DONE for one sample, OPEN for another); each part is named.

**Checker.** `check_lct1.py` re-reads every quoted `path:line` excerpt with `git show 4b78b6fcd1:<path>` and fails on
any mismatch; it checks that every row carries one of the four status words and that every prediction cell carries
one of the four tags. A planted-error twin (`--twin`, one excerpt altered by one word) must fail. Outputs
`check_lct1.out` and `check_lct1_TWIN.out`.

## Part B: the choice rule (fixed before the map is written)

From the rows the map marks OPEN AND RUNNABLE ON DISK, run at most two, chosen in this order:
1. the two sides' stated predictions differ for the test (from the record or the literature); a test where both sides
   predict the same thing is not run;
2. the most independent objects on disk with the needed quantities (power), and a planted 0.05 dex dependence must be
   recoverable at p < 0.05 in a known-answer run on the same sample, or the test is reported NO POWER and not graded;
3. a test that the record has already graded with a frozen word on the same data with the same grader is not re-run.
If no row qualifies, Part B runs nothing and says so.

## Part B: pieces frozen now (for a SPARC residual test, the likely candidate)

If test (6) is chosen:
- **Data:** the SPARC rotmod files and `SPARC_Lelli2016c.mrt` as loaded by QX8's `load_sparc()` (read-only import);
  `SPARC_table.txt` is never used. QX8's mask and per-point weights; QX8's exact-field corrections from
  `closure_2026_11_06/QX8_sparc_exact_field/parts/{canonical,alt}/NNN.npz`, interpolated over Upsilon as PD1 does.
- **Residuals, per galaxy, per footing** (weighted mean over the galaxy's masked points of
  log10 g_obs - log10 g_pred, weights QX8's W):
  - **E0** form B: the exact field (law + QX8's T) at fixed Upsilon_disk = 0.50, Upsilon_bulge = 0.70 (QX8's fixed-U
    row; PREDICTION given kappa, nothing fitted per galaxy);
  - **A0** the bare law: the algebraic law, T = 0, at the same fixed Upsilon (PREDICTION given kappa);
  - **EB** the record's grader as PD1 runs it: the exact field at each galaxy's best Upsilon on QX8's grid
    (FIT: one Upsilon per galaxy to its own curve).
- **Per-galaxy measurement error** sigma_i^2 = (velocity term: 2 / ln10 times the weighted point error, divided by the
  square root of the effective number of points) ^2 + (distance: eD / (D ln10))^2 + (inclination:
  2 cot(i) eInc[rad] / ln10)^2. Distance moves log g_obs by -dlog D at fixed g_bar; inclination moves it by
  -2 dlog sin i.
- **Statistic:** Spearman rank correlation between each residual and each property, two-sided permutation p-value
  (20,000 permutations, fixed seed 20261205), on galaxies with a finite property and residual.
- **Multiple comparisons:** Holm at 0.05 over every (property x residual type) test, separately per footing; the family
  size is printed.
- **Intrinsic scatter:** maximum likelihood of r_i ~ N(mu, sigma_i^2 + s^2) per residual and footing; s with a
  bootstrap 68 % interval (1,000 resamples of galaxies).
- **Known answers (must pass, or the property's word is NOT DECIDED (KNOWN ANSWER FAILED)):**
  - K1 shuffled: each property permuted among galaxies once (seed fixed): no test Holm-significant on either footing;
  - K2 planted: r_i -> r_i + 0.05 * z_i, where z_i is the property's rank-normalised value scaled to unit standard
    deviation (a 0.05 dex change per standard deviation), on the real residuals: the planted property recovered at
    raw p < 0.05 for each physical property on E0 on both footings; reported per property (a property that fails K2
    reads NO POWER for 0.05 dex);
  - K3 the grader: QX8's pooled rms at the best Upsilon reproduces PD1's P2 SPARC base on both footings to 0.0005
    (0.0563 / 0.0558 within rounding as printed in the record).
- **Words per property** (per footing; the footings are reported separately; if they disagree the word is
  NOT DECIDED (FOOTINGS DIFFER)):
  - physical properties: **CORRELATES BEYOND ERRORS** (Holm-significant on E0 or A0), **DOES NOT CORRELATE AT THIS
    POWER** (no test Holm-significant and K2 recovered), **NO POWER** (K2 not recovered);
  - measurement properties (inclination, distance, distance method, quality flag): **MEASUREMENT CORRELATION**
    (Holm-significant) or **NO MEASUREMENT CORRELATION**; never read as physics;
  - EB results are reported beside, as a FIT row (the best Upsilon absorbs a galaxy's level).
- **Predictions to be frozen in departure D-B, before any Part B number:** the property list, which are physical and
  which are measurement, the bare law's, form B's and LCDM's stated prediction per property (LCDM only as the record or
  the literature states it, FROM THE LITERATURE (PROVISIONAL)).

A second test, if chosen, is frozen the same way in a departure committed alone before any of its numbers.

## Part C (NEEDS.md)

For each test that needs data not on disk: the dataset, where it is published (HTML look-ups only, generic wording,
PROVISIONAL), its size, what a frozen test would look like and its forecast power. No fetch.

## House rules

Write only inside this folder. Commit order: this file alone; MAP.md with its checker; Part B code and known answers;
Part B outputs; NEEDS.md and RESULT.md. Changes after this commit go in an append-only DEPARTURES.md, each entry
committed alone before use. Compute: one or two processes, nice 17, under 2 GB each.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
