# WFI2 addendum A6: the sky area (also for WFI3)

2026-12-22. Committed alone with the area program, before any result at another area was read. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

## Why

WFI2 and WFI3 took 3833 square degrees for the DESI DR1 BGS group catalogue. Lane ENV1 noted that this is too large (its own footprint 2601), and another session measured 2550 to 3000. Checked here (`wfi2_a6_area.py`, `wfi2_a6_area.out`):

| way | square degrees |
|---|---|
| the catalogue's own VMAX, galaxies at its magnitude limit, matter 0.315, six redshift slices | **2718 to 2727** |
| the same with matter 0.30 / 0.25 | 2689 to 2720 / 2595 to 2696 |
| rows over the density where no small hole lies within 24 arcmin (two settings) | 2629, 2870 |
| any circle of 5 arcmin holding a galaxy (counts ragged edges in full) | 3226, an upper limit |

VMAX gives one value at every redshift only for matter 0.315, so that is what its makers used. **Taken: 2720. Bracket: 2600 and 3000.** 3833 is wrong. The number of galaxies per volume was 29 per cent too low.

## What it can and cannot move

The area enters in one place: simulated star masses are put on DESI's scale by equal number per volume. The sky's own speeds and places do not use it. WFI1 does not use it.

**Not blind.** All published and corrected numbers are known, and so is the size of the shift in the simulated star-mass limits (0.03 to 0.3 dex lower). What it does to the words is not known.

## Runs

The corrected copy of A5 (masses and labels repaired, "ML"), with the area changed in the lines that hold it and nothing else, fresh stores, at 2720, 2600 and 3000. Also the copies M and B of A5 at 2720 (WFI2's main program only).

## Control

The sky's nine speeds and nine places at 2720 must equal those of A5's ML run (1e-9). If not, nothing is read until the reason is found. The checks each program demands are run first; a failed check means NOT EVALUABLE.

## Rules

1. **ML at 2720 gives the words** of WFI2 (main and rows), A4 and WFI3 (`real fixed`), on each footing. They replace those of A5.
2. If 2600 or 3000 gives another word: "HANGS ON THE AREA" is added. If M or B at 2720 gives another word: "HANGS ON THE REPAIR".
3. "Slower" and "closer in" keep A5's lines (3 errors in both programs: STANDS; 2 to 3 in either: WEAKENED; below 2: WITHDRAWN).
4. **The law's withdrawn lead stays withdrawn**, whatever A4 reads. Whether UniverseMachine now agrees with the sky on the red share in all nine classes (each within 2 errors) is written down; if so it is a question to reopen, not a lead.
5. Red galaxies (A3 as observed, `wfi2_red_need.py`, `wfi2_red_share.py`): given beside the older numbers, no word.
6. The second program of WFI2 runs at 2720 with its own store. A difference in any word is stated.
7. Left over from A5 and run now as information, where they run unedited: the second programs of WFI1 (on ML) and WFI3 (ML, 2720), `a4_attack.py` 2 and 3, `a4_eaten.py`, A4's rows, `wfi2_a4_escape.py`.

A change that favours the law is checked as hard as one that does not. No row is added after the numbers are read unless marked post hoc.

Termination line: WFI2 A6; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
