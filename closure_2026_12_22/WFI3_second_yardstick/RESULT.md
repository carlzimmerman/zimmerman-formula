# WFI3 result: a second simulation, with gas, stars and black holes

2026-12-22. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. "Cold" means cold dark energy, never a particle.

## Answer

**NOT SETTLED any more.** The first word was SIMBA DOES AS THE FIRST SIMULATION DID. At the right sky area (WFI2's `ADDENDUM_A6.md`: 2720 square degrees, not 3833) the first program keeps it, the second does not, and its word changes with the random draw. By our own reading Simba cannot be used for or against anything here: the box is too small.

This is not evidence for the law. The law was not tested here.

| x (0 the sky, 1 the first simulation) | first program | second program |
|---|---|---|
| g - r (main), 2720, median of six draws | 0.79 +- 0.17, the old word in all six | **0.51 +- 0.24, BETWEEN; FITS THE SKY 2, BETWEEN 3, old word 1: HANGS ON THE DRAW** |
| star formation, 2720 | 0.73 +- 0.18, the old word in all six | **0.47 +- 0.23, BETWEEN 4, old word 2: HANGS ON THE DRAW** |
| g - r at 2600 / 3000 | 0.79 / **0.55 +- 0.17, BETWEEN: HANGS ON THE AREA** | not run |
| star formation at 2600 / 3000 | 0.77 / 0.67, the old word | not run |

The unconverted distance scale (WFI2, weak point 1) makes 3000 the row closest to the truth.

## Numbers as first published (area 3833)

Scale: 0 is the sky, 1 the first simulation's light halos.

| | first program (fault corrected) | second program (blind) |
|---|---|---|
| x, bluest in g - r (main) | **0.80 +- 0.19** | **0.81 +- 0.19** |
| x, highest star formation | 0.92 +- 0.21 | 0.68 +- 0.22 |
| chi-square against the sky, 18 numbers, g - r / star formation | 29.2 / 30.3 | 36.7 / 20.8 |
| check with random colours | pass | pass (chance 0.87) |

**Corrected for the two scales of the DESI catalogue** (lane MSS1; rule in WFI2's `ADDENDUM_A5.md`, outputs in WFI2's `a5_corrected/ML/`), first program: x **0.70 +- 0.17** (g - r), 1.00 +- 0.19 (star formation); chi-square against the sky 26.0 / 35.4; check with random colours pass. The word stays on both, and stays FRAGILE: with g - r the upper edge is 1.05, just above the line of 1 below which the word would be BETWEEN. The second program was not run again here.

The first output read 0.90 +- 0.20; it counted 114 galaxies without light as blue (DEPARTURES 6).

## What the attack leaves

- **The scale does not measure "light halos".** Random colours land at about 0.64 to 0.78 as well. The word means "not like the sky" and no more. "Simba confirms the first simulation's light halos" is false: at equal halo mass its blue galaxies have more companions than red ones, not equally many.
- **Plain means are weaker.** Mean speed offset: sky -0.107, Simba -0.019 (g - r) or +0.031 (star formation), box scatter 0.052: 1.5 and 2.4 errors from the sky. Mean place: 1.9 and 1.7 errors.
- **The error is somewhat small.** Other recipes give 0.22 to 0.26 and mostly remove the bad chi-square.
- **Rows that lose the word:** Simba's own division by star formation 0.48 +- 0.22 and by colour 0.51 +- 0.21, isolation margin 0 (0.62 and 0.58), star-mass scatter of 0.15 dex (0.62): BETWEEN. Nothing inside 120 kpc, g - r, 0.46 +- 0.25: FITS THE SKY, but not by star formation (0.72). Youngest stars 0.26 +- 0.18, also FITS THE SKY, but with a bad fit (chance 0.009).
- **A false rescue:** star mass within 30 kpc gives FITS THE SKY only because tiny satellites borrow the stars of their big neighbour.
- Unchanged by depth, centrals only, rank within centrals, companions' mass, each line of sight alone.

## By-products (post hoc)

- **Red galaxies' companions.** Simba places them as the sky does; the first simulation puts too many close in (WFI2, `wfi2_red_share.out`). This is why WFI2 withdraws the lead of the law.
- **Published lensing** (Mandelbaum et al. 2016, arXiv 1509.06762, Table 3; ratios worked out here): blue over red halo mass at equal star mass, joined, -0.351 +- 0.067 dex. Simulations with their own colours give -0.16 to -0.25, with links that match the sky's company -0.18 to -0.29 (`wfi3_lensing_ratio.out`). The sky's blue galaxies look somewhat lighter still, by 1 to 3 errors; star masses and error sharing were not matched. It leans the same way as the speeds and decides nothing.

## What it would take

A gas simulation with a box several times larger, and star masses with the survey's errors in it.
