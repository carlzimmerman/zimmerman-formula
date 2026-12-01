# VET1 FROZEN CRITERIA: two information-only contamination vetoes beside the sealed DR4 wide-binary scorer

Written and committed 2026-12-01, before Gaia DR4 opens (2026-12-02 06:00 EST). No DR4 byte exists in this repository.
Owner's words in chat, 2026-12-01: "Yes, freeze them" (to: freeze the `spurious_signal` veto and the RV-jitter veto as
information-only rows beside the sealed scorer, no verdict weight). Committed alone; never edited after commit; any
change goes in `DEPARTURES.md` or a new dated file. kappa = 1/2 FITTED; footings never pooled; not theory closed.
Nothing here says the data favour the framework.

## 0. What this does not touch

Not `PREREGISTRATION_DR4.md` or its amendments, not the 16-row cut table, the estimator, the strictness ladder, the
NSS screen, the D2 rows, A1-A3, the notes of 2026-11-05 / 11-05b / 11-05c / 11-15 / 11-15b / 11-28, CQ2's seal,
CFG816 / CFG825, `dr4_outcome_map.py`, the DP3 wrapper or its runbook. **VET1 has no verdict weight for any theory, form
B included.** The headline word for form B on DR4 wide binaries stays the 11-05 reading (owner decision 2026-11-15).
If a VET1 row disagrees with the headline, both are stated in the same sentence; the headline stands.

## 1. Input

- The primary DR4 catalogue written by step G8 (`wide_binaries_dr4.csv`, `--cut13 cones-literal`), unchanged.
- The frozen pipeline's own fit (`--catalog` path, the one that gives the headline gamma-hat), unchanged, run on
  subsets of that catalogue. Both footings (a0 9.36e-11 canonical, 1.13e-10 alt), both frozen g_ext values, never
  pooled.
- Per-star columns fetched by `source_id` (inlist upload) for the stars of that catalogue only: this is a new archive
  query and needs its own owner line `GO VET1` in `OWNER_APPROVAL_DR4.md`. It is not covered by any GO given so far.

## 2. Veto V1: ESA's spurious-signal / scan-angle flag

- **Source.** The DR4 table or column that ESA's published DR4 documentation describes as flagging spurious
  (scan-angle-related) astrometric signals. Its exact name is recorded from ESA's data model at step G1, before any
  data row of it is read.
- **Rule.** A star is vetoed if ESA's documentation states a recommended flag value or threshold and the star meets it.
  If the documentation gives a boolean / categorical flag with no stated recommendation, any value other than "no
  spurious signal" (null / 0 / the documented clean value) vetoes. **If the product exists only as a continuous
  statistic with no documented recommendation, or does not exist, V1 is NOT EVALUABLE** and no threshold is chosen.
- The documentation text used (URL, UTC, sha256) is recorded before the first query.

## 3. Veto V2: radial-velocity jitter (per-source summary, not the epoch spectra)

- **Rule (Katz et al. 2023, A&A 674, A5, the DR3 RV-variability criteria, frozen as written here).** A star is vetoed
  if `rv_nb_transits >= 10` **and** `rv_renormalised_gof > 4` **and** `rv_chisq_pvalue <= 0.01`.
- If DR4 has no `rv_chisq_pvalue` (the draft data model of 2026-09-29 does not list it), the rule is the first two
  conditions alone; this fallback is fixed here, not chosen on the day.
- Columns renamed in DR4 are mapped through a spec JSON of names only, as in SPM1.
- Stars with no RV or fewer than 10 transits are not vetoed (V2 cannot see them). The epoch RVS table is not used.

## 4. Rows computed (information only)

For each footing separately:

| Row | Pairs used | Purpose |
|---|---|---|
| P | the G8 primary catalogue | reference; must reproduce the headline gamma-hat exactly |
| V1 | P minus every pair with either star vetoed by V1 | scan-angle artefacts |
| V2c | P restricted to pairs where both stars have `rv_nb_transits >= 10` | matched control for V2 |
| V2 | V2c minus every pair with either star vetoed by V2 | RV jitter, against its own control |
| V12 | P minus every pair vetoed by V1 or by V2 | both vetoes |

Each row prints: N pairs, pairs removed, gamma-hat +- sigma_fit, and the shift from its reference (V1, V12 against P;
V2 against V2c) in units of the reference's sigma_fit. A row with fewer than 1,000 pairs, or with the fit failing, is
printed as NOT EVALUABLE with its N.

## 5. How the shifts are read (stated now, no verdict weight)

- Contamination by unresolved companions can only raise the velocity ratio (prereg, one-sided). A veto that removes
  contaminants should move gamma-hat **down or not at all**.
- **"Consistent with contamination"**: a veto lowers gamma-hat by >= 2 sigma_fit of its reference.
- **"No contamination signal from this veto"**: |shift| < 2 sigma_fit.
- **"Veto raises gamma-hat"** (shift >= +2 sigma_fit): stated as an anomaly of the veto (it removes low-ratio pairs
  preferentially), not as evidence for a boost.
- None of these words changes, gates or replaces the headline, the sigma_sys(b) gate or any D2 row. The 3-sigma rule
  of the headline is not used here; 2 sigma_fit is a reporting line only.

## 6. Checks before any DR4 number (code is written after release, tested on DR3 first)

- **K1** On DR3 (the existing local DR3 build), row P reproduces the DR3 pipeline gamma-hat to 1e-9.
- **K2** On DR3, V2 runs with DR3's own `rv_nb_transits`, `rv_renormalised_gof`, `rv_chisq_pvalue` (all present in
  DR3) and prints its rows; DR3 numbers are a code-path test, never a result.
- **K3** A veto that flags no star reproduces P exactly.
- **Twin 1** (`VET1_MUTATE=1`): V2's `>` inverted to `<=` on `rv_renormalised_gof`; K-test that the vetoed count
  changes must fail.
- **Twin 2** (`VET1_MUTATE=2`): pairs removed only when **both** stars are vetoed (instead of either); a K-test on a
  planted one-star-vetoed pair must fail.

If K1-K3 fail, or a twin does not bite, the word is NOT READY and VET1 rows are not printed on DR4.

## 7. When

After step G8 and the owner's `GO VET1`. Not part of the wrapper; nothing in VET1 delays G10-G14 or O15.
