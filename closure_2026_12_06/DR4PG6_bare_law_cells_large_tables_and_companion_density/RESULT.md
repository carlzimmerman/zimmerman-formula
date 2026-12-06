# DR4PG6 result: bare-law cells with large tables and planted companion densities

**POST HOC IN DESIGN.** The data velocities were seen by DR4PG1. Information only.
The registered Gaia DR4 wide-binary label stays **UNDECIDED** on both footings.
kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. Rule 6 and P9 stay ADOPTED. This lane adopts nothing.

## Lane word: NO WORD

| cell | word | lines not passed |
|---|---|---|
| BLc | NO WORD | K8 |
| BLa | NO WORD | K6, K8, twin (b) not biting |

- No cell passed every line, so under the frozen rule there is no data run.
- **Stage E is NOT RUN.** No data velocity was read in this lane.
- Everything below comes from mock skies.

## Stages A to C

- **Known answer: PASS.** DR4PG4's BLc calibration was re-run from the copied code. All 134 fit chunks equal DR4PG4's files exactly (`pg6_known.out`).
- **Stage A (companion fault, K7 on TC skies, K = 4,096): PASS in both cells.** This test uses planted companion densities in place of the scaled shift (`pg6_stageA.out`).
  - BLc: mean A 0.9930, −0.152 sigma-bar, coverage 0.550.
  - BLa: mean A 0.9989, −0.028 sigma-bar, coverage 0.650.
  - The twin with the old scaled shift still reads low, as it must.
- **Stage B (large tables): built at K = 16,384** for both cells' node and companion tables, from prior-draw histograms (`pg6_prior.out`, `pg6_tables.out`).
- **Stage C (error factor): λ frozen before stage D** (`pg6_stageC.out`). λ is SD(A-hat) / mean(sigma_A) on 200 CALNR Newton skies.
  - BLc: λ = 1.0509.
  - BLa: λ = 1.0508.
  - Every stage D error is multiplied by λ.

## Stage D: calibration on fresh grading skies

Fits are U+V with the headline LC rung. Readings are in sigma-bar (the mean of the error bars). Sources: `pg6_cal_BLc.out` and `pg6_cal_BLa.out`.

**K lines**

| line | BLc | BLa | mark / band |
|---|---|---|---|
| K1 | Newton −0.137, planted +0.147: PASS | Newton −0.170, planted +0.050: PASS | \|.\| ≤ 0.2 |
| K2 | coverage 0.695 / 0.680: PASS | coverage 0.685 / 0.700: PASS | 0.63–0.73 |
| K3 | SD / bound 0.926: PASS | SD / bound 0.928: PASS | as frozen |
| K4 | p<0.05 in 0.015: PASS | p<0.05 in 0.015: PASS | as frozen |
| K5 | C +0.227, cover 0.733: PASS | C +0.224, cover 0.700: PASS | as frozen |
| K6 | HI −0.877 (cover 0.567); LO +0.802 (cover 0.567): PASS | HI −0.895 (cover 0.433, FAIL); LO +0.781 (cover 0.600): **FAIL** | as frozen |
| K7 | TC 1.0126, +0.252; cover 0.650: PASS | TC 1.0008, +0.020; cover 0.617: PASS | 0.5; 0.53–0.84 |
| K8 | A = 0.3: +0.066; band floor A = 1: +0.317: **FAIL** | A = 0.3: +0.030; band floor A = 1: +0.316: **FAIL** | 0.2 |

**Twins, each with its bite**

| twin | BLc | BLa |
|---|---|---|
| (a) planted boost A = 1 | +0.147; bite (fitted with BLa) −5.47: PASS | +0.050; bite (fitted with BLc) +5.35: PASS |
| (b) central companions only | +0.227; bite (L2) −1.70: PASS | +0.224; bite (L2) **−0.70: does not bite** |
| (c) distance trend | bite L0 +34.3: PASS | bite L0 +34.7: PASS |
| (d) mass +5 % | bite L0 −7.15: PASS | bite L0 −7.24: PASS |

**Twin (b) in BLa did not bite.**
- Its bite read −0.70 against a required |bite| of at least 1.
- The criteria ask for a twin that does not bite to be replaced before grading.
- This one was only seen at grading, so it was not replaced after the fact.
- The cell word does not depend on it: BLa already fails K6 and K8.

**Second path** (NR 0–39 and C 0–29; mark |mean| ≤ 0.1 and SD ≤ 0.3 sigma-bar)
- BLc: mean(A1 − A2) +0.031, SD 0.094: PASS.
- BLa: +0.035, SD 0.090: PASS.

## K8 in detail: mean bias and its standard error per planted A

The SE is the standard error of the mean of A, divided by sigma-bar.

| cell | A = 0 (NR) | A = 0.3 (K8m) | A = 1 (P) | A = 1 (K8f, band floor) | A = 1 (TC, with companions) |
|---|---|---|---|---|---|
| BLc | −0.137 ± 0.065 | +0.066 ± 0.100 | +0.147 ± 0.098 | +0.317 ± 0.097 | +0.252 ± 0.128 |
| BLa | −0.170 ± 0.067 | +0.030 ± 0.089 | +0.050 ± 0.105 | +0.316 ± 0.116 | +0.020 ± 0.127 |

The numbers carry two readings, given here at equal strength.

- **Noise around a bias the size of the mark.**
  - The band-floor family sits about 1.2 standard errors above the 0.2 mark in BLc and about 1 in BLa.
  - At the same A = 1, the P family reads +0.147 (BLc) and +0.050 (BLa).
  - In BLc the gap between P and K8f is about 1.2 combined standard errors.
- **A small A-dependent bias, with the band-floor family the worst case.**
  - In both cells the mean rises from about −0.15 at A = 0 to positive values at A = 1.
  - The band-floor family reads +0.32 in each cell independently.
  - In BLa that family's SD / sigma-bar is 1.17 with coverage 0.570, so its error bars there are too small.

## What this means for the chain

- The companion fault is fixed: stage A passes in both cells.
- The error factor is 1.05 in both cells.
- The remaining fault is a bias of about 0.3 of an error bar at the band floor (A = 1, K8f), larger than the 0.2 mark, in both cells.

A later lane would have to remove or bound that band-floor bias, and BLa's HI coverage, before any cell can pass.

See also `closure_2026_12_05/DR4PG4_per_pair_gamma_with_faults_fixed/ERRATUM_2026-12-06.md`.

## Departures (`DEPARTURES.md`; each committed alone before use)

- **D1 (5c15cb76b8):** the companion-population grading skies were drawn in two halves of the pairs, to stay within memory.
- **D2 (da70fe4c63):** the coordinator stopped stage C at 17:55 UTC on 12-06 to protect the shared disk.
  - Stage C was discarded and re-run whole after the disk had read at least 160 GB three times, 5 minutes apart.
  - Guard changes (b857730249): disk floor 158 GB; at most 4 processes when less than 60 % of memory is free.
- **D3 (d5ed3dd93b):** BLc's stage D went over the 1.5 GB per-process cap (peak 1.92 GB), because only the first chunk was checked. The fits were unaffected: all 128 chunk files are whole.
- **D4 (c920397b28; code e619912f85):** BLa's first chunk read 1.61 GB and the stage stopped itself; that chunk's file was kept.
  - The coordinator gave the go to continue.
  - The first-chunk check was raised to 2.2 GB, and memory, disk and the local model were checked every 2 minutes, with a rule to pause all but 4 workers.
  - BLa's peak was 2.13 GB per process. Memory free never fell below 93 %, and no pause was needed.

No departure changed a frozen line, mark, twin, seed or number.

## Compute tally (from every stage log)

About 68 CPU hours in all.

| stage | CPU (s) | wall (s) |
|---|---|---|
| known answer | 34,291 | 3,735 |
| prior draws to 4,096 | 29,980 | 3,219 |
| prior draws to 16,384 | 92,593 | 9,832 |
| grading skies | 2,490 | — |
| stage A fits | about 2,700, plus the table builds | — |
| stage B tables | — | 122 |
| stage C (complete run) | 9,664 | 1,105 |
| stage D, BLc | 41,759 | 5,219 |
| stage D, BLa | 30,638, plus 69 for the first chunk that stopped | 3,229 |

## Lightest re-run

    caffeinate -i nice -n 17 python3 -I -B pg6_cal.py --stage report --tms BLc
    caffeinate -i nice -n 17 python3 -I -B pg6_cal.py --stage report --tms BLa

Each takes about 2 minutes. They re-grade from the committed λ (`pg6_stageC.json`) and the fit files in `work/fits6`.

## Not done

- **Stage E (data run): NOT RUN.** No cell passed.
- **Tables at 32,768 skies:** not built.

## Earlier lanes' work folders this lane still reads

From reading the code; this was not traced in a run.

- **DR4PG2 `work/tables`:** read by the base `Row` that stages C to E use.
- **DR4PG3 `work/tables/{BLc,BLa}_DEL.npy`:** read by the second path.
- **DR4PG1, DR4PG4 and DR4PG5 `work/`:** not read by any remaining stage.
  - The one exception is a re-run of the known-answer check, which reads DR4PG4's `work/fits`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
