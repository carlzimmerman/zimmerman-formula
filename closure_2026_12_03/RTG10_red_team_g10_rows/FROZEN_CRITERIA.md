# RTG10 — FROZEN CRITERIA: red team of the data assumptions behind form B's failing G10 rows

- Committed ALONE, before any number of this lane.
- Owner's standing rule of 2026-11-13: red-team the data teams' assumptions behind every failing row.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

## Rows (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md` lines 54-57)

- G10b: FG1 Upsilon-tilt, canonical +0.170 against the 0.15 line (bootstrap sd 0.127); alt +0.090 PASSES.
- G10c: low-surface-brightness discs. AGC 114905 sits -0.73 dex below form B and the HUDs -0.65 dex (canonical; alt
  from CDT1). Malin 1: no mechanism.
- G10d: X-ray ellipticals, 7 systems at 2-8 R_e: +0.210 / +0.189 dex against the 0.15 line (Kroupa IMF).

## For each row and footing

1. **The carrier.** Name the source data's assumption that carries the miss: inclination, distance, mass-to-light
   ratio or IMF, gas mass, hydrostatic equilibrium, or another named one. Cite the source paper and the record lane.
2. **Its stated uncertainty.** The 1 sigma, or the systematic range, stated in the source paper or in a committed
   record file, with the exact quotation and location. No guessed value. If no uncertainty is stated, say so; the
   word is then FAILS.
3. **The rule (fixed now).** Carry that one stated uncertainty at +-1 sigma, or across the stated range, through the
   row's own statistic, recomputed with the row's own committed code where it exists.
   - **NOT DECIDED (RED TEAM)** if the row's statistic crosses its own frozen line inside that range.
   - **FAILS** otherwise.
   - A row moves only between FAILS and NOT DECIDED, never to PASSES.
   - Malin 1 ("no mechanism") stays FAILS unless a mechanism is shown, which is not this lane's job.
4. **Check.** One independent SI recomputation of each headline number, by a second route.

## Twin

A planted uncertainty 10x larger than stated must flip any row that is within 10 sigma. A planted zero uncertainty must
reproduce the committed FAILS.

## Working rules

- nice 17, at most one worker. The agent writes only in this folder and commits nothing.
- No home paths. Web lookups allowed for the source papers' stated uncertainties; quote them exactly. Never read the
  quarantined LCDM_FRIED_CHICKEN or REDTEAM_LCDM_PRIEST folders.
- Deadline 16:40 UTC.
