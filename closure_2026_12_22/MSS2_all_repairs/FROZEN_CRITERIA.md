# MSS2 FROZEN CRITERIA: RBS1, KND1 and LVM1 again with star masses, red/blue labels, the rule for "lone" and the law's average all repaired

2026-12-22. Committed alone, before any program of this lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

**This lane is not blind for its author.** What was seen before this file is listed in `SEEN_BEFORE.md`, kept apart so that the writer of the second program can leave it closed. That writer is blind, and a word counts as final only if both programs give it.

## Data
As in the three lanes: DESI DR1 BGS group catalogue v1.0, KiDS-Legacy north, the Wisconsin catalogue (masses, central speeds, seven spectral coefficients), MaNGA JAM. No new download.

## Repairs
Flag means Z_ASSIGNED_FLAG: 0 a DESI redshift, -1 an SDSS redshift. A match to the Wisconsin catalogue is within 1.5 arcsec and 0.002 in redshift.

- **R1, label.** QUIESCENT of flag -1 is stricter than that of flag 0. An index is made from the Wisconsin catalogue: a straight line in the seven coefficients (each over CALPHA_NORM), Wisconsin log star mass and redshift, fitted to QUIESCENT (0 or 1) on a random half of the matched flag 0 galaxies of z 0.02 to 0.25 and Wisconsin mass 10.6 to 11.6. The cut is where that half has its own red share. Every flag -1 galaxy with a match gets the label of the index; flag 0 keeps QUIESCENT; flag -1 without a match keeps QUIESCENT and is counted.
- **R2, star mass.** As MSS1: flag -1 goes to DESI's scale by a shift per colour, fitted on matched flag 0 galaxies (z 0.02 to 0.25, Wisconsin mass above 10, 4 sigma clip): 1, log M - 11, z - 0.1, (log M - 11)^2. The colour is the repaired one.
- **R3, colour and brightness.** G_R and (ABS_MAG_R - APP_MAG_R + distance modulus) of flag -1 are shifted by the difference of two straight lines, flag 0 less flag -1, in log M (Wisconsin), z and the index, per repaired colour. They only enter side rows.
- **R4, lone.** Main rule for hosts: no measured galaxy with star mass above the host's less 0.5 dex within 1 Mpc (projected) and 1500 km/s, and no unmeasured target brighter than 1 magnitude fainter than the host within 300 kpc. Companions are at least 0.5 dex lighter than the host. "Heaviest within 1 Mpc" replaces "brightest within 1 Mpc" in the reported rows.
- **R5, the law's average.** In LVM1's motion side and in KND1 every pair counts in the law's mean speed with its chance to be a true companion: one less the background's share in its ring (never below 0.02). RBS1 does this already.
- **R6, random points.** LVM1's light side uses 60 random points per host.

Everything else, samples, fits, lines and words, is each lane's own frozen plan: RBS1 922493e47f, LVM1 91c33e47a7, KND1 5f2a1a67c0. Their programs run on a copy of the data tree. The edits that R4 to R6 and the rows below need are made by exact text replacement and kept as `patches/*.diff`.

## Checks first, before any speed or shear of the repaired sample is read
- **MB1, label.** On the half of the matched flag 0 galaxies not used: the index agrees with QUIESCENT for at least 90 per cent, and the red share by index and by QUIESCENT agree within 0.02 in each of six cells (Wisconsin mass 10.7 to 10.9, 10.9 to 11.1, 11.1 to 11.3; z below and above 0.1).
- **MB2, mass.** After R2, flag -1 and flag 0 have the same median (new less Wisconsin) within 0.02 dex in 10.7 to 10.9, 10.9 to 11.1, 11.1 to 11.3, red and blue.
- **MB3, colour and brightness.** The same for both within 0.02 magnitudes in those bins.
- **MB4, the law's average.** Mock speeds with the law's own spread for N = 2.9 (red) and 1.2 (blue) at each pair's own distance and mass, on the real hosts, with the real background shares: LVM1's motion side must give N back within 5 per cent (mean of 60 mocks), each colour, canonical. The old average is shown beside it.
- The lanes' own known answers and twins (RBS1 KA1 to KA3 and twins; KND1 KA1, KA2, KA5 and twins, KA4 against the repaired LVM1 numbers; LVM1 KA1 to KA3 and twins), run on the repaired tables, before the real runs of that lane.

If MB1 to MB4 fail, the repair is mended in the open (DEPARTURES.md) before anything real is read. A lane whose own checks fail is NOT EVALUABLE, except KND1's KA2 as worded, whose fault is on record (its D1); the corrected KA2 counts.

## Words
Each lane's own frozen words, per footing: RBS1 (gap in the companions' speeds), KND1 word 1 (central speed) and word 2 (stars weighed inside), LVM1 (does light feel the extra pull). Eight words.

- **FINAL**: both programs give the same word. It replaces MSS1's word on the page, whichever way it goes.
- **OPEN BETWEEN PROGRAMS**: they differ. Then neither is quoted as the lane's word.
- **[FRAGILE]** as in each lane: a stress row changes the word. Rows added to each lane's own list, and counted:
  - lone by the old rule (no measured galaxy within 1 magnitude or brighter);
  - the index label for every host with a match, flag 0 too, hosts without a match left out;
  - hosts of flag 0 only.
- Reported, never counted: the catalogue's own label for flag -1; lone with nothing heavier than the host less 1.0 dex (companions stay at least 0.5 dex lighter).
- RBS1's old stress rows "isolation 1.5 magnitudes" and "isolation by star mass" become "none within 0.7 dex" (counted) and the old rule above.

**This closes the question for this catalogue.** After it, RBS1, KND1 and LVM1 are not run again on DESI DR1's group catalogue, unless a new fault is shown first and on other grounds than the words.

## Also run, own frozen lines
CLF4's step B (`CLF4_moving_galaxy/clf4_fall.py`) takes LVM1's speeds and lens sums. It runs again, unedited, on the repaired ones, in a copy. Its page belongs to another session, which is told the numbers.

## What each outcome would mean
- A gap confirmed: at equal star mass lone red galaxies need more than twice what blue ones need, more than known gas allows. The law fed by known matter has no answer; ordinary halos expect a gap of this kind.
- Not settled: these data cannot say whether known gas is enough.
- Light share near 1 or above one half: light and companions feel the same extra pull. That holds for halos and for the law alike and favours neither.

Termination line: MSS2; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
