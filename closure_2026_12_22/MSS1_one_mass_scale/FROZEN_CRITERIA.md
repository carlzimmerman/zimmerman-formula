# MSS1 FROZEN CRITERIA: RBS1, KND1 and LVM1 again with all star masses on one scale

2026-12-22. Committed alone, before any program of this lane and before any speed, weighed mass or shear was read with corrected masses. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt, never pooled.

## The fault
Found by lane LDR1 (its amendment A1) and checked here. LOGMSTAR in the DESI group catalogue mixes two star-mass scales. Galaxies with a DESI redshift (Z_ASSIGNED_FLAG 0) carry DESI's masses. Those with an SDSS redshift (flag -1) carry the Wisconsin catalogue's own number: median offset 0.000, 95 per cent of the red and 77 per cent of the blue matched ones agree within 0.005 dex. DESI's masses lie lower, by 0.16 dex (red) and 0.09 dex (blue) in the median of all matched ones. Of the hosts of log star mass 10.9 to 11.3, 13 per cent of the red and 18 per cent of the blue have flag -1; of those with a central speed 24 and 32 per cent; of the weighed MaNGA galaxies more. KND1's own scale check printed +0.000 for blue galaxies, which was the sign of it, and I passed it.

## Correction
Every flag -1 galaxy goes to DESI's scale: new = LOGMSTAR + d, with d a straight line in LOGMSTAR and redshift, one per colour, fitted to (DESI less Wisconsin) of all flag 0 galaxies that have both numbers, z 0.02 to 0.25, Wisconsin mass above 10, clipped at 4 sigma. Nothing else changes. The published programs of the three lanes run unedited on a copy of the data tree in which only LOGMSTAR differs; hosts, pairs, central-speed calibration and lens sums are all rebuilt from it.

## Checks first
- MA1: the rebuild with the old masses gives RBS1's catalogue and pair table back exactly.
- MA2: after the correction, flag -1 and flag 0 galaxies have the same median (new less Wisconsin) within 0.02 dex in each 0.2 dex bin from 10.7 to 11.3 (Wisconsin mass), red and blue.

## What counts as changed
For each lane and footing, the frozen words of that lane, given by its own program:
- **STANDS**: word the same. Numbers are replaced by the corrected ones on the page, with a note.
- **CHANGED**: another word. The old word is withdrawn on the page and in the notes, and the new one stands, whichever way it goes.
A lane whose own checks fail on the corrected data is NOT EVALUABLE.

Extra row, no word: hosts with flag 0 only, which needs no correction.

**Expected by hand, written now:** RBS1 and LVM1 stand (0.9 each). KND1 word 1 stands (0.8). KND1 word 2, canonical, may change (0.4): the stars weighed inside get heavier, by about 10 to 20 per cent, the need outside grows less, and blue galaxies had only 0.11 left.

Termination line: MSS1; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
