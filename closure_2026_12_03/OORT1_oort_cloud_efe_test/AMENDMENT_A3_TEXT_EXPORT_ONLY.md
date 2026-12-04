# OORT1 Amendment A3 (IN FORCE): the third run uses the plain-text export only, with a frame check first

Committed alone, after the owner decision `closure_2026_12_03/OWNER_DECISION_2026-12-03_OORT1_RUN_ON_TEXT_EXPORT.md`
(the owner's words: "yes run it on the text export") and before any cut, count, comparison or statistic is computed from
the CODE catalogue. Written by the coordinating session.

Information only. Adopts nothing; changes no registered label. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6
and P9 stay ADOPTED; form B stays the adopted form. Everything in Amendment A2 that is not named below stands unchanged:
the frozen statistic V, the window in original 1/a, no perihelion cut in the primary, the control and the bound B, the
word rule of A2 section 5, the overlap reading, the sensitivity rows, twins T1-T5, the gate.

## What has been seen (disclosure)

Stated in `FETCH_LOG.md` (third fetch) and in departure D-OORT1-02: the over-cap search-result page was opened before
its line count was compared with the cap, and its table header, the markup of its class column and its first rows were
read; the header and three rows of the text export were read. Nothing was computed. The coordinating session has read
the first line (the column header) of the text export. Both earlier looks (81 and 87 comets) are disclosed in A2
section 0. The run is not blind.

## 1. The one file

The run reads `_external_data/oort1_comets_code/codec_results_original_preferred.txt` only (sha256
96ab1ecd94cfe7f69749041a8c045c473bc36cca567f3e9612520350582eff94; 370 lines: one header and 369 rows; 77,330 bytes; the
search was made at the original stage, preferred solutions only, with no filter on 1/a, q or class). The run refuses the
file if its sha256 differs.

The file `results_original_preferred.html` is not read again by any script, and no quantity taken from it enters any
reading, sensitivity row or check. In particular its quality classes are not used.

## 2. The quality rule

The text export has no class column, so A2 section 1.5 ends at its last branch, Q-D, which is fixed here as the rule of
the run: keep comets whose original-1/a uncertainty (the export's `drecip(a)` column, in the unit of its `recip(a)`
column, 1e-6 per au as recorded in `FETCH_LOG.md`) is at most 20. The sensitivity row "all classes" of A2 becomes "no
uncertainty cut". No row uses quality classes.

## 3. The frame check (new; a gate, run before any V)

Reason: the web page's table header calls the orbits osculating and heliocentric, while the search was made at the
original stage and the epochs seen are those of original orbits. A2 section 1.6 says the lane stops if the frame is not
J2000 ecliptic. This check decides that from data already held, with a pass line fixed now.

- Shared comets: those in the text export that are also in the 2017 catalogue J/MNRAS/472/4634 already held (sha256 in
  `FETCH_LOG.md`), matched by designation with the normalisation of A2 section 4. All shared comets are used, before
  any cut.
- Quantity: for each shared comet, the angle on the sky between the perihelion direction computed from the export's
  (omega, Omega, i) and the one computed from the 2017 catalogue's original-orbit (omega, Omega, i), both by
  `oort1_common.py`'s direction routine.
- **Pass line: at least 30 shared comets, median angle at most 0.2 degrees, and at least 90 % of shared comets within
  1.0 degree.** (A different equinox would give about 0.6 degrees or more for every comet; an equatorial frame would
  give tens of degrees.)
- If it fails, or if fewer than 30 comets are shared: the lane stops, no V is computed, no word is given, and the
  numbers of the check are reported.
- Reported beside it, for information and with no gate: the difference in original 1/a between the two catalogues for
  the shared comets (median and 90th percentile of the absolute difference), and the number of comets of the 87 not
  found in the export.

## 4. Order

This file committed alone -> the frame check (its script committed with its output) -> if it passes, the A2 run's code
committed -> one run -> an addendum appended to `RESULT.md`. Departures only in `DEPARTURES.md`. Never written: that the
data confirm, support, rule out or close anything.
