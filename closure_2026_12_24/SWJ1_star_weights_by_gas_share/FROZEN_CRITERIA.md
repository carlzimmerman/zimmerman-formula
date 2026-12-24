# SWJ1 frozen criteria: is the gas-share puzzle in the star masses?

2026-12-24. TEST lane of GPN1. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 2888.3) / alt (3490.5) km^2/s^2/kpc, never pooled.

## Question
Gas-rich discs turn slower than the law says at one ordinary mass (-0.062), and so do their companions (-0.059). Both would be false if the listed star masses were too heavy in step with gas share. Here stars are weighed by their motions, with no model of starlight and no colour.

## Sample
MaNGA galaxies in the JAM table (one entry each), quality 1 or more, Sersic n below 2.5, b/a 0.20 to 0.77, z above 0.01; hydrogen seen at 5 errors with confusion chance under 0.1 (HI-MaNGA), or in FASHI, or in ALFALFA; star mass msS on GSH1's own scale from the Siena atlas, distance cz (H0 70). Ordinary mass 10^9.5 to 10^11.4. 888 discs.

## Weighing
JAM total mass M inside the half-light sphere r (table 4). g = GM/r^2; ordinary matter there M g/(g + a0); less the gas inside (exponential disc on the hydrogen size-mass relation, 1.33 for helium); twice the rest = weighed stars W.

## The one number
k = dex by which msS is too heavy per unit of x (log gas over stars less GSH1's middle at that ordinary mass), at fixed ordinary mass (own level per 0.25 dex). x holds msS itself, so random errors of msS push k down when x is built from msS, and errors of W push it up when x is built from W. Both are read. The two unknowns (k, and how the scatter is split between msS and W) are solved from the two readings with made-up galaxies drawn from the same sample, their size of error tuned to the scatter seen. The two raw readings are always shown: the truth lies between them if errors are random.

Error e = chance (300 redraws), half the range over the seven METHOD rows of swj1.py, and 0.04 for the joining (from the planted runs), in quadrature.

## What each trend needs (computed before any reading of k)
| trend | k needed |
|---|---|
| discs' line widths: slope -0.062 to zero (`swj1_needs.out`) | 0.42 +- 0.15 (alt 0.44); 0.13 brings it to 2 errors |
| companions: seen -0.059, law reads +0.015 - 0.18 k (CGS1, doubt 2) | 0.41 +- 0.10 |
| edge less inside on SPARC, -0.050 +- 0.014, gets worse by 0.013 to 0.017 per 0.1 of k (`gsh1_radii.out`) | below 0; k = 0.11 costs one more error |

## Forecasts of the rivals
- Star masses are the whole story: k = 0.41 or so. Pull goes with the stars, masses right: k = 0. CIG2's blue against red, 0.22 dex, spread along colour, would give roughly 0.05 to 0.2.

## Words, each footing
- **STAR MASSES CARRY IT**: k within 2 joint errors of both needs, more than 2 e above zero, AND k below 0.11 (edge less inside not made worse by more than one error). By the record's own numbers these pull against each other, so this word is close to out of reach; said here beforehand.
- **STAR MASSES CARRY A PART**: k more than 2 e above zero, else. Say how much of each trend, in per cent.
- **STAR MASSES DO NOT**: k not above 2 e, and k + 2 e below 0.155.
- **CANNOT TELL**: anything else.

FRAGILE if any METHOD or SAMPLE row of swj1.py changes the word (the row with colour in the fit is shown, no word).

## Known beforehand, and tests
- Numbers of galaxies, the spread of x (0.34), the planted runs, the needs above. Nothing that sets weighed against listed mass by gas share was looked at. Known from the record: CIG2 (blue catalogue masses too heavy against red ones by 0.22 +- 0.06), GSH1's rows, CGS1's doubt.
- Planted (`swj1_plant.out`): k = 0 comes back +0.02, -0.05, -0.01; 0.30 as 0.31 and 0.29; 0.15 as 0.18; -0.20 as -0.11 (poor below zero). Raw readings err by -0.07 to -0.15 (listed) and +0.09 to +0.21 (weighed), as feared. A first form of the joining failed this test and was mended before any reading.
- My guess: PART 0.4, CANNOT TELL 0.3, DO NOT 0.3.

## Could mislead whatever the word
Tilts, random motions, a dark share that goes with gas share; only the inner half of the stars is weighed; the law's own pull is taken off, so this is a test of consistency for the law (row "JAM's own halo" does without it).

SWJ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
