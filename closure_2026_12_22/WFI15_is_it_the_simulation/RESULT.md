# WFI15 result: the simulation is flexible enough to hold the misfit, but only through one knob, the scatter of star mass at a given halo, and that knob is mostly star-mass error. Without it the simulation is A PART, not the answer

2026-12-22. Criteria 66e82e9c35 (alone); programs, checks and amendment A1 c51e837214, before the fit. **Information only; adopts nothing; no gate word moves.** kappa = 1/2, 5.41 and L* FITTED; no footing enters. "Cold" means cold dark energy, never a particle.

## Words

| | word |
|---|---|
| **Main reading, as frozen** | **THE SIMULATION EXPLAINS IT.** No counted row of 9 changes it. Read the next line with it |
| The same with the scatter held at UniverseMachine's own (post hoc) | would be **A PART**: share 0.36 to 0.82, chance 0.01 at best, 1e-11 or less with DESI's galaxies |
| Any way of giving galaxies to halos, no penalty | ONE FITS (chance 0.17, 0.09, 0.27, 0.10), at the noisy end of the grid |
| Simba, the one simulation here with gas | **DOES NOT** fit all three (chance 1e-4); CANNOT TELL for one pairing of four |

EXPLAINS says "the ranges are wide enough", not "this is the cause". No existing simulation was shown to fit.

| chi-square for 9 | KiDS + DESI | KiDS + fresh | DECADE + DESI | DECADE + fresh |
|---|---|---|---|---|
| UniverseMachine as it comes | 166 | 77 | 174 | 85 |
| all knobs free in their ranges | 10.0 | 4.6 | 6.5 | 4.2 |
| without gas | 13.6 | 13.7 | 11.1 | 13.9 |
| **scatter held at UM's 0.19 dex** | **68** | **21** | **70** | **24** |
| the same, UM's own star masses as the start | 109 | 34 | 111 | 37 |
| scatter alone free | 15 | 18 | 14 | 17 |

## By what factor each cause moves the box (light, middle, heavy class)

| cause | light, 60 to 300 kpc | pull from speeds | numbers |
|---|---|---|---|
| gas as in Simba, in full | 0.78 0.76 0.74 | 0.83 0.80 0.82 | 1 1 1 |
| gas, middle of the range (half) | 0.88 0.87 0.86 | 0.91 0.90 0.91 | 1 1 1 |
| sigma_8 0.77 for 0.823 | 0.97 0.95 0.92 | 0.98 0.97 0.95 | 0.98 0.97 0.93 |
| concentrations 10 per cent lower | 0.97 0.96 0.94 | 0.99 0.98 0.97 | 1 1 1 |
| orphans dropped for kept | 0.95 0.97 0.99 | 1.09 1.14 1.30 | 0.84 0.82 0.72 |
| orphans as fast as other satellites | 1 1 1 | 1.09 1.15 1.26 | 1 1 1 |
| order by peak speed for the middle recipe | 1.02 1.01 1.01 | 1.01 1.03 1.05 | 1.10 1.09 1.14 |
| scatter 0.22 for 0.17 | 0.96 0.90 0.83 | 1.09 1.06 0.94 | 1.01 0.93 0.81 |
| scatter 0.26 for 0.17 | 0.86 0.75 0.63 | 1.19 1.10 0.87 | 1.00 0.84 0.62 |
| *sky over the box (KiDS, DESI)* | *0.61 0.74 0.60* | *1.14 1.01 0.76* | *1.05 0.94 0.67* |

**All but the scatter, added up:** light 0.88 0.86 0.85 (+- 0.10 0.11 0.12), pull 0.90 0.89 0.90 (+- 0.08 0.09 0.10), numbers 1.00 0.99 0.99 (+- 0.08 0.07 0.12). One vector per cause, for WFI19: `wfi15_ranges.json`.

- **Gas** lowers light and pull nearly together, so it cannot split them. It takes 12 to 14 per cent off the light and leaves the rest.
- **Scatter** is the one thing that lowers light, keeps the pull of light and middle galaxies up, and thins out heavy galaxies' companions: the shape of the misfit.
- **Orphans** sit in the inner third of the halo and move at half its circular speed, others at 0.7 to 0.9. Placing, not only number, is in doubt. This works against a rescue: faster orphans lower sky over box in pull to 1.05 0.88 0.60, near the light's 0.61 0.74 0.60; but the full fit then worsens (22 for 9 on KiDS + DESI, chance 0.009), with companion numbers 10 to 20 per cent short.
- **Simba** by number: light 0.80 0.81 0.83 of UM's, pull 0.93 0.96 1.00, numbers 1.02 0.89 0.80. With 0.3 dex of noise put on its star masses it fits all four pairings (0.34, 0.83, 0.12, 0.41); with 0.2 dex only the fresh ones above 0.05.

## The strongest objection, and what was tried to break the word (post hoc)

1. **The fit wants scatter 0.26 (0.24 on the fresh sky).** UM has 0.19; print 0.17 +0.03 -0.05. My range was 0.05 on both sides. With 0.03 the chance is 0.077 and the word stays; with 0.03 and no gas it is 0.023.
2. **Halo scatter and star-mass error cannot be told apart here.** The measure saturates: 0.24 to 0.26 means an error of about 0.3 to 0.35 dex on UM's true masses, and 0.26 is the end of the grid. At an error of 0.16 or 0.20 dex, all other knobs free, DESI's sky still fails (chance 3e-6 and 1e-4) and the fresh sky fits (0.4, 0.7). So this is WFI13's repair in other clothes. **WFI14 judges it; do not count it twice.**
3. **Clustering does not forbid it.** At scatter 0.26 all galaxies have 5, 6, 12 per cent fewer neighbours at 3 to 12 Mpc; with WFI12's numbers added and all clustering held to UM's, chance 0.21 to 0.42.
4. **A real gap between light and matter is not needed, nor excluded:** its best factor is 1.00 (0.89 to 1.11), 0.89, 0.94, 0.86 (each +- 0.12). A gap of 0.70 costs 8.6, 3.6, 5.5, 1.3 in chi-square. Planted on a mock sky it is noticed (3.2 to 9.4), not far above my line of 4.

## Checks

- (a) This box against WFI10's: pulls within 0.9 per cent, numbers within 2.5: **one of 18 numbers missed the 0.02 line** (random draws scatter as much). My rule said NOT EVALUABLE until understood; amendment A1 explains it, before the fit. Fresh sky, light class, far shell: 1.09, 1.03 when averaged. Light within 0.3 per cent.
- (b) Mock sky from one variant found again (halo mass within 0.013 dex). (c) Planted 0.70 noticed. (d) Shuffled halo masses thrown out.

## Limits

- One program, no blind second one. Everything called post hoc was done after the word was known.
- Gas is Simba's halo against UM's at equal rank; up to a third of it may be how the two catalogues define a halo. TNG300, the gentler case, was not at hand; its size in print as the range (0.3 +- 0.15 of Simba's) changes nothing (chance 0.36).
- sigma_8 and concentration are analytic, not run. With the scatter held they run to the ends of their allowed span.
- In `wfi15_moves.out` the rows "0.30" and "0.40 for 0.17" both mean 0.26. DESI's ring counts of `wfi15_orphans.out` lack fibre losses; WFI5's have them. Part 4 of `wfi15_break.out` (share of lone galaxies) is not a like-for-like count: not used.
- Expected beforehand: A PART 0.45, EXPLAINS 0.15.

## In print (abstracts and extracts only)

Galaxies tuned to clustering overpredict lensing by 20 to 40 per cent ([Leauthaud 2017](https://arxiv.org/abs/1611.08606), [Lange 2021](https://arxiv.org/abs/2011.02377)); how galaxies fill halos can account for much of it, gas for about 10 per cent ([Chaves-Montero 2023](https://arxiv.org/abs/2211.01744), [Contreras 2023](https://arxiv.org/abs/2305.09637)); lower for a low sigma_8 ([Amon 2023](https://arxiv.org/abs/2202.07440)); one 2026 paper sees none ([UNIONS](https://arxiv.org/abs/2606.23651)). Scatter: [Lehmann 2017](https://arxiv.org/abs/1510.05651). Simba's halo numbers: [Sorini 2022](https://arxiv.org/abs/2111.13708).

Would help, not fetched: TNG300 halo and galaxy catalogues near redshift 0.2.

Termination line: WFI15; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
