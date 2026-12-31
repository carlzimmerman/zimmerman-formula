# OSS1 result: can one sound speed make the gas-rich ultra-diffuse galaxies slow and leave the SPARC dwarfs on the law?

31 December 2026. Rules `FROZEN_CRITERIA.md` (committed alone first), `DEPARTURES.md` D1. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle. One program, not blind.

## Word by the page: NOT EVALUABLE (the page's mutation did not turn)

The main scan reads **NO SOUND SPEED DOES BOTH**, on the canonical row and on every row without a vote. But the page's mutation (the galaxies' depth V_N times 3) also read "none". That mutation was badly chosen: it made the galaxies so deep that no c_s up to 40 km/s cuts their pull to HBM1's range, so it could never turn. By the page, the word is NOT EVALUABLE. It stays so.

After the fact, with no vote (D1): a mutation that only makes the galaxies' own cut see a shallower body, with the SPARC bin left where it is, turns the word at once (c_s 4 to 8 km/s does both). So the program can say yes when the two samples differ in depth.

## What the numbers show

203 ultra-diffuse galaxies (91 from the record's sample A, 112 from Zhou et al.'s B); their V_N = sqrt(G M_b / R) runs 17.8 to 34.3 km/s (10th to 90th per cent). 35 SPARC discs (quality 1 or 2, inclination 30 degrees or more) have the same depth at their last point. Those 35 sit on the law already: median log10 g_obs / g_law = -0.045.

| c_s (km/s) | ultra-diffuse, model offset | SPARC bin, observed over model |
|---|---|---|
| 0 | 0.000 | -0.045 |
| 7.5 | -0.121 | +0.057 |
| 12.5 | **-0.259** (in HBM1's range) | +0.195 |
| 15 | -0.326 | +0.266 |
| 20 | -0.442 | +0.365 |
| 22.5 | -0.491 | +0.407 |

The ultra-diffuse galaxies reach HBM1's range [-0.53, -0.22] only from c_s = 12.5 km/s. By then the model cuts the SPARC dwarfs by 0.2 dex or more, and those dwarfs are measured on the law. The two columns are mirrors because the cut depends on V_N alone, and the two samples have the same V_N.

Rows, no vote: a0 = 0.94e-10, a density at R in place of the mean (factor 4 pi), and SPARC quality 1 only (15 discs) all give the same picture: no c_s does both.

## What it means

A cut that depends only on how deep the ordinary matter sits cannot tell an ultra-diffuse galaxy from a SPARC dwarf of the same depth. The miss of the ultra-diffuse galaxies needs something they have and the SPARC dwarfs lack (their size at given mass, how they were found, or how their speeds are measured from single line widths, as HBM1 found), not a single sound speed.

## Limits

- The page fixed the density (mean inside the outermost radius) and radius; the proposal left both open. A cut that uses size at fixed depth would be another test.
- The page's mutation was wrong; the word is NOT EVALUABLE by its own rule, whatever the scan reads.
- Ultra-diffuse galaxies are read at their gas radius from single line widths; SPARC discs at the last point of a full curve.
- It says nothing about form B or about the rest of the proposal.

## Files

`oss1.py` → `oss1.out` (scan and rows), `oss1_mutate.out` (the page's mutation); `oss1_after_mutation.py` → `oss1_after_mutation.out` (after the fact, no vote).
