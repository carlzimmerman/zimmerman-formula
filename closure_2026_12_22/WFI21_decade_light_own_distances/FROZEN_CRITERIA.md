# WFI21 FROZEN CRITERIA: DECADE's light round lone galaxies again, with the survey's own source distances and all of the sky

2026-12-23. Committed alone, before any program of this lane and before any tangential signal on the sky WFI7 left out was read by it. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately, never pooled. "Cold" always means cold dark energy, never a particle.

## 1. Why
WFI7 read light round lone galaxies of equal star mass at 0.66 of simulated halos on DECADE. Two things were makeshift there: the distances of the background galaxies (DES Y3's shapes, stretched to DECADE's published means), and the sky (324 blocks of those that hold DESI's lone galaxies; all 638 are on disk now). Its two near distance bins read 0.50 +- 0.08, its two far ones 0.77 +- 0.06, and nobody knows why.

## 2. What is new
- **Source distances:** `nz_source` in `2pt_decade_ngc_20241128.fits` and `2pt_decade_sgc_20250218.fits` (1,324,800 bytes each, public CosmoSIS library; sha256 25e0c104... and 9f778ae7...), north and south apart. Errors on the four means, the authors' own: 0.0163 0.0139 0.0101 0.0117 north, 0.0161 0.0140 0.0101 0.0117 south.
- **Sky:** all 638 blocks, 50.9 million shapes, against 20.9.
- **A slip mended:** WFI7 used the north's shear bias in the south too. South: -0.0133 -0.0226 -0.0367 -0.0572.

## 3. Not blind, and what is known
- WFI7's reading on the 324 blocks, all of it. KWH2 read light round 36,415 lone galaxies on nearly all of this sky (star mass 10.3 to 11.5, another lone rule): KiDS and DECADE say the same there, ordinary halos fitted with free masses are fine. SUP2, WGH2, WGH3 read pairs. So f_light near 0.65 is what I expect; the new part is new to this measurement, not to this project.
- **Seen for this page** (no shape opened): the bending strength per bin with the new distances over WFI7's, lens at 0.10 / 0.20 / 0.30: bin 1 1.07 / 1.13 / not used, bin 2 1.00 / 1.00 / 0.99, bin 3 0.99 / 0.98 / 0.97, bin 4 1.01 / 1.02 / 1.02. **So the borrowed distances cannot be why the near bins read low; the right ones put bin 1 lower still.**

## 4. Measure
WFI7's, unchanged (its sections 3 to 6, addenda A1 and A2): catalogue, classes, lone rule, rings, simulation, random points (60 per lens), repair of extra sources round red galaxies from the start, errors, words, lines. Changed: section 2 above; and in the error of f_light the half difference between two assumed shapes gives way to the authors' errors, all four means moved together by one error (half the range). A bin counts if its published mean is more than 0.2 behind the lens, as before.

**New part:** lone lenses on cells of sky that WFI7 could not use. **Old part:** the rest.

## 5. Questions and words

**Q1. WFI7's words on the whole sky,** same lines: all galaxies per footing (ORDINARY HALOS / THE LAW ON PLAIN STARS / NEITHER / CANNOT TELL), colours (BLUE PULLS LESS IN LIGHT TOO / NO DIFFERENCE / CANNOT TELL). They replace WFI7's words for DECADE. Graded on the new part alone as well: another word there adds NOT THE SAME ON NEW SKY. FRAGILE if a counted row changes the word. Rows: WFI7's 18, "other shape" now being WFI7's borrowed one, and a 19th: all four means lower by two of the authors' errors. NOT EVALUABLE if a word hangs on the repair (A2).

**Q2. Do near bins read lower than far ones? New part alone,** since the old part raised the question. d = f(bins 1, 2) less f(bins 3, 4), same lenses, its error from redraws of lenses (larger of jackknife and bootstrap) and the authors' distance errors.
- **NEAR BINS READ LOW, REPEATED:** d + 2 errors below 0.
- **NOT REPEATED:** |d| within 2 errors of 0 and d more than 2 errors above WFI7's -0.28.
- **CANNOT TELL:** anything else.
Whole sky beside it, no vote. If REPEATED, f_light is to be quoted as a range, near and far.

**Q3. Can the law on plain stars serve red and blue alike?** WFI7's sum (`wfi7_rival.py`): one number of star masses, 1.15 to 2, the same for both colours; six amplitudes, chi-square for 5, per footing.
- **THE LAW ON PLAIN STARS FAILS ON THE COLOURS:** chance below 0.001 with KiDS and DECADE joined, and below 0.05 on DECADE alone.
- **PASSES:** joined chance above 0.05.
- **CANNOT TELL:** anything else.
Beside it, no vote: halos with one factor for all; one factor per colour; shape to 300 kpc and to 1 Mpc.

**Q4. Could wrong distances bring the light up to 1?** All four means moved lower together (the published shape shifted) until f_light is 1.
- **DISTANCES CANNOT MEND IT:** that takes more than 5 of the authors' errors (0.08), and f_light + 2 full errors is below 1.
- **THEY COULD:** 2 errors or fewer. **CANNOT TELL** between.
The same shift is given for the near bins to meet the far ones. This takes the authors' shapes as right; sources at the lens that no survey sees (WFI17) are another matter and stay open.

**Q5. What the later sums make of it.** DECADE's light goes into WFI20's fit (one halo for light, companion speeds and numbers; ways A and S2; DESI's galaxies and the fresh sky) and into WFI19's sum of ordinary causes, by WFI20's graft. WFI20's lines: NO ONE HALO FITS below 0.01, ONE HALO FITS above 0.05, CANNOT TELL between. WFI17's factor for the light is left as it is; it was measured on both surveys and does not rest on DECADE's shapes alone. Words of WFI19 and WFI20 stay with KiDS's light, as frozen there; if DECADE says otherwise that is written on their pages.

## 6. Checks before the reading
WFI7's (a) planted signal within 0.02; (b) cross shear; (c) random points as lenses; (d) counts, expected to fail and repaired by A2; (e) crowded galaxies, DECADE over KiDS and near over far within 3 errors of 1. New: **(f)** this lane's program on WFI7's 324 blocks with WFI7's distances and shear bias gives WFI7's lenses and sums back (lenses the same; amplitudes within 0.005 for the lenses' own part, which has no random draw); **(g)** a sky planted with sources drawn from the authors' distances, lens by lens, gives 1 within 0.02. If anything but (d) fails: NOT EVALUABLE until understood in the open.

## 7. Second program
By another hand, from this page and a hand-off with file paths and column meanings, without WFI7's programs or any reading: lone lenses, shear sums, repair, f per class, Q1's chi-squares against halos, Q2 and Q4. The simulated signal per class may be taken from the hand-off as a table, since KWH2, WFI17 and WFI11's blind program have checked it. FINAL only if the words agree; if they differ the milder word counts and is FRAGILE.

## 8. What may be said
f_light says as much about the simulation as about the sky (WFI7). A LAW word in Q1 is no win for the law while lighter halos fit as well and light and speeds ask for different star masses (WFI7, WFI10). Halos lighter than the simulation's are neither for nor against form B.

**Expected, written now:** f_light 0.64 +- 0.05. Q1 LAW ON PLAIN STARS 0.6 per footing, NEITHER 0.25. Colours BLUE PULLS LESS 0.5, CANNOT TELL 0.5. Q2 REPEATED 0.35, NOT REPEATED 0.25, CANNOT TELL 0.4. Q3 FAILS 0.45, CANNOT TELL 0.45. Q4 CANNOT MEND IT 0.9. Q5 no one halo on DESI's galaxies 0.7; with the causes in, a fit 0.8.

Termination line: WFI21; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
