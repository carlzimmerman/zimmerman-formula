# WFI13 result: noisy star masses do NOT explain why light, speeds and companion numbers do not fit one halo mass, at the noise that has been measured. About twice as much would nearly do it, and light would still be a fifth low

2026-12-22. Criteria fac95258bb, alone, before the fit. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED. No footing enters. "Cold" means cold dark energy, never a particle.

## Answer

**NOISE DOES NOT EXPLAIN IT** [FRAGILE: three of six rows say ONLY WITH MORE NOISE THAN MEASURED: light from DECADE, speeds within 1000 km/s, speeds inside 150 kpc]. No row says NOISY STAR MASSES EXPLAIN IT.

| extra noise in star mass, dex | 0 | 0.1 | 0.2 | 0.3 |
|---|---|---|---|---|
| chi-square for 5, DESI (chance) | 28.9 (3e-5) | 23.2 (3e-4) | 17.6 (0.004) | 12.7 (0.03) |
| chi-square for 5, fresh sky | 21.6 (6e-4) | 18.1 (0.003) | 12.9 (0.02) | 8.9 (0.11) |
| light over the simulation's, KiDS | 0.62 0.74 0.60 | 0.62 0.75 0.63 | 0.63 0.79 0.70 | 0.65 0.85 0.81 |
| the same, DECADE | 0.81 0.64 0.52 | 0.81 0.65 0.54 | 0.83 0.69 0.60 | 0.86 0.73 0.70 |
| companions over the simulation's, DESI | 1.05 0.94 0.67 | 1.03 0.92 0.71 | 1.02 0.93 0.79 | 1.02 0.96 0.92 |
| pull by speeds over the simulation's, DESI | 1.15 1.01 0.76 | 1.10 0.99 0.78 | 1.07 0.94 0.82 | 1.02 0.90 0.86 |

The line is 11.1 (chance 0.05). It is reached at 0.25 dex on the fresh sky and just not by 0.30 on DESI. Measured noise beyond the simulation's own is 0.09 to 0.15 (RBC1); there the chances are about 0.001 and 0.01.

## In plain words

- **Noise is a real part of it, for the heavy class.** With 0.3 dex the missing companions of heavy galaxies come back (0.92 instead of 0.67) and the speeds come close to 1.
- **It does not lift the light enough.** At 0.3 dex light is still 0.77 on average. That is the size of the published "lensing is low" (20 to 40 per cent).
- **If 0.2 dex of noise were the whole story, the fit without noise would miss by a chi-square of 4.9** (tried on a simulated sky); the sky misses by 28.9 and 21.6.

So a measurement of DESI's star mass errors would settle how much of the knot is bookkeeping: 0.3 dex would take most of it away, 0.15 leaves it standing. Errors that two catalogues share (the mix of heavy and light stars, dust) do not show in RBC1's comparison.

## Agreement with the blind program

Its rows, written before this lane: chi-square for 8 of 28.3, 25.2, 19.6, 15.8, 12.6 at 0 to 0.4 dex (`../WFI10_one_halo_for_all/second_program/attack.out`). By its numbers too the chance is still below 0.05 at 0.3.

## Slip in WFI10 repaired

Its DESI row with 0.1 dex read 20.8; it should be 23.2. Same word.

**Not a win for the law:** noise acts on the simulated side; the law on seen matter keeps its needs.

**Expected before:** ONLY WITH MORE 0.6, DOES NOT 0.25, EXPLAINS 0.15.

Departure: the first start stopped at a missing `import time` before anything was computed. Files: `wfi13.py`, `wfi13_check.out`, `wfi13_real.out`, `wfi7_sim_2720_0.3.out`.

Termination line: WFI13; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
