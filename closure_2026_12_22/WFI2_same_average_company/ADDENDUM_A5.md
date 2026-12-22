# WFI2 addendum A5: one scale for star masses and colour labels (also for WFI1 and WFI3)

2026-12-22. Committed alone, before any speed, place or count of this lane was read on corrected data. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

## Why

Lane MSS1 (criteria 554033f122, result c7589ae891) showed that LOGMSTAR, QUIESCENT, G_R and ABS_MAG_R of the DESI group catalogue are on two scales: rows with Z_ASSIGNED_FLAG -1 carry the Wisconsin values. WFI1, WFI2 and WFI3 read these columns, for the sky and also for putting the simulated star masses on DESI's scale. Flag -1 rows among galaxies above log M 10.3 with a redshift: near 13 per cent, far 6 to 7, deep below 2.

**Not blind.** The lane that found the fault has said what it expects: WFI1 keeps its word; WFI2 keeps the slower blue companions, but on canonical goes from BETWEEN THE TWO to FOLLOWS THE KIND, alt unchanged. No file here shows that run, so it is treated as a claim to test. Everything published by WFI1 to WFI3 is known too.

## Four copies of the catalogue

| copy | star masses | red/blue label |
|---|---|---|
| **O** | as published | as published |
| **M** | flag -1 moved to DESI's scale by MSS1's fit (`mss1_build.py`, `shift`) | as published |
| **ML** | the same fit, taken by the repaired label | flag -1 with a Wisconsin spectrum: the label MSS1's spectral index gives (`mss1_label.py`); others as published |
| **B** | MSS1's blind program's own correction | as published |

Nothing else changes. G_R is not repaired, so the row "purer colours" still mixes scales and cannot decide anything. Flag -1 rows are not dropped: that would drop crowded places.

The programs run **unedited**, in copies of their folders outside git, with fresh stores. The simulated masses are matched to each copy's own counts.

## Control

O must give back the published `wfi2.json` and `wfi2_a4_real.json` number by number (1e-9). If not, nothing below is read until the reason is found.

## Rules

1. **ML gives the words**, on each footing, of WFI1 (main), WFI2 (main and rows), WFI2's A4, and WFI3 (`real fixed`). They replace the published ones. The checks each program demands are run on ML first; a failed check means NOT EVALUABLE.
2. If M or B gives another word than ML on a footing, "HANGS ON THE REPAIR" is added.
3. **"Blue galaxies' companions are slower at equal company"**: plain mean offset on ML. At least 3 errors below zero in this program and in the second one: STANDS. Between 2 and 3 in either: WEAKENED. Less than 2 in either: WITHDRAWN. The same lines for **"they sit closer in"**, with the weighted mean of the nine places.
4. **The law's withdrawn lead stays withdrawn**, whatever A4 reads here. Its reason was that the simulation puts too many companions close to red galaxies. Should the corrected sky agree with UniverseMachine on the red share in all nine classes (each within 2 errors), that is written down as a question to reopen, not as a lead.
5. Red galaxies: A3's "as observed" mass f and `wfi2_red_need.py`, `wfi2_red_share.py`, given beside the published numbers, no word. A3's word stays not to be carried.
6. The second program (`second.py`, `a4_second.py`, `a4_calibrated.py`, `a4_combos.py`) runs unedited on ML with its own store. A difference in any word is stated.

A change that favours the law is checked as hard as one that does not. No row is added after the numbers are read unless it is marked post hoc.

Termination line: WFI2 A5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
