# EFH1 AMENDMENT A1 (2026-12-09): steps 1-2 on disk, no network

Committed alone, after step 0 and before any per-galaxy field for a HUD or a SPARC galaxy is computed or read.

## Why

Step 0's frozen word is **ROOM** on both footings (`efh1.out`): K-b holds (fewer than half the HUDs are reachable at
the reference maximum) but K-a fails, because under reading B (baryons-only Newtonian source, boosted by the law) the
WALLABY reference p95 is 0.235 / 0.212 a0, and the median HUD needs 0.507 / 0.509 a0, a ratio of 2.2 / 2.4, under the
frozen 3. Under reading A (the field read as the actual field) the ratio is 11.3 / 13.7. So the frozen rule sends the
lane to step 1. The brief puts a typed GO from Carl in front of any network fetch. **No fetch is needed:** the record's
own all-sky estimator and its inputs are on disk:
- `gext_vectors_2026/src/gext_estimator.py` (the sibling tree next to this repo, read only): Chae 2021 Sec. 3.1, 2M++
  (54,488 sources) + MCXC, GATE-A r = 0.889 against Chae's Table 3, GATE-B Virgo 11.6 deg, independently re-verified
  (validation/VERDICT.md, UPHELD);
- its inputs `data/raw/2mpp_vizier.tsv`, `mcxc.tsv`, `sparc_table1_vizier.tsv` (9.4 MB in all);
- HUD positions: `RAW10_g10c_raw_hi/samples.json`; distances: RAW10's D (v_CMB / 70) x 70 / 73, the estimator's own
  H0 = 73 footing, as for SPARC.
So steps 1 and 2 run on disk, with the method frozen here first. If Carl wants a different field method (2M++ / CF4
reconstructions, Desmond's maps) that needs a fetch, that is a later lane after his typed GO.

## Field method (same for every sample)

- The estimator's maxclu call, exactly as `run_pipeline.py` makes it: `eN_at(ra, dec, D, completeness=True,
  missing_baryons_x8=True)`; noclu (`completeness=False, x8 False`) as a sweep. The estimator returns e in Chae's unit
  (1.2e-10); e on each footing = e x 1.2e-10 / a0.
- **K-S (control):** the SPARC values re-computed here reproduce `gext_vectors_2026/data/gext_vectors.csv`
  log_eN_maxclu to 1e-6 dex on every matched galaxy.
- Two readings, each graded, never pooled with each other: **A (the record's actual-field convention, Carl's 11-12
  reading; maxclu already carries the x8 all-baryon factor):** x_e = e. **B (baryons-only Newtonian source):**
  x_e = e nu(e). Sweep (information): Chae's +0.100 dex scale offset applied; noclu.
- The EFE is applied with step 0's exact AQUAL + EFE table: log S(y, x_e) at each graded point's own y.

## Grades (per footing x reading)

- **G10c:** S_HUD median of Delta_law - log S(y, x_e) with a row bootstrap (4000, seed 20261209). FRIDA rows are graded
  only if their positions are on disk; otherwise reported as NOT GRADED here. AGC 114905 and the RHC1 rows: per row,
  where a position is on disk. G10c **REACHES** iff the S_HUD median >= -0.10.
- **G10a:** the faithful PD1 grade (SRF2's `Data.P` capture, 175 SPARC, per-galaxy Upsilon refit, AGE1's arithmetic):
  each point's prediction multiplied by S(y_point, x_e of its galaxy), with y_point SRF2's per-point, per-Upsilon y.
  PASSES iff rms <= 0.066 and median Upsilon in [0.5, 0.8]. A galaxy with no position gets x_e = 0 (counted, reported).
- **G10b:** SRF2's proxy t = QX11 t + (PD1 tilt with the field - PD1 tilt without); |t| <= 0.15 (AGE1's g10b_word).
- **G10d:** not regraded (its statistic needs the SPS M/L chain); reported as the shift of the median Upsilon in dex,
  information only.
- **SPARC R5 rows (LAW2):** median Delta with the field, beside.

**Words, per footing x reading (as the brief):**
- **EFE CLOSES G10c** iff G10c REACHES and G10a PASSES;
- **MOVES (+x dex)** iff the S_HUD median rises by >= 0.10 dex and G10a PASSES;
- **NO** otherwise (with the shift printed). A G10a failure is printed beside.

## Controls

- K0: x_e = 0 for every galaxy reproduces RAW10's HUD medians (-0.507 / -0.545) and the PD1 G10a rms (0.05627 /
  0.05583, within 5e-4) with PASSES.
- K-S above.
- MUTATE: every field x 100 -> the HUD median must move toward Newton by > 0.3 dex (the grade can see a field).

## By-hand guess (before any field value)

HUDs sit in low-density field environments; their fields come out like WALLABY's: median e ~ 0.004 (A) / 0.06 (B).
At those fields the HUD median moves by < 0.02 dex (A) and ~0.05-0.10 dex (B). G10a: at reading B the SPARC dwarfs
rise by a similar amount; with Upsilon refit, G10a PASSES on A, marginal on B. **Guess: NO / NO on A; NO (or MOVES
barely) on B; G10c does not reach on any reading.**
