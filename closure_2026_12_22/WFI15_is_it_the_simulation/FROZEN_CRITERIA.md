# WFI15 FROZEN CRITERIA: is the simulation the reason why light, companion speeds and companion numbers of lone galaxies do not fit one halo mass?

2026-12-22. Committed alone, before any run of this lane. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled; none enters here. "Cold" means cold dark energy, never a particle.

## What is measured

All three forecasts of WFI10 come from one box, UniverseMachine (UM) on Bolshoi-Planck: matter alone, one recipe that puts galaxies into halos, companions followed by formula once their halo is lost (orphans). This lane replaces the recipe and adds what the box lacks, and asks how far each of the three moves, class by class (log star mass 10.6 to 10.9, 10.9 to 11.2, 11.2 to 11.7). Sky numbers, lone rules, rings, speed fit and errors are WFI10's, WFI7's and WFI4's, unchanged. DESI's numbers of companions are WFI5's, as in WFI10.

**Knobs.**

1. **Assignment.** Star masses are given to halos anew by number, in order of v = v_vir(peak mass)^(1 - alpha) x (highest speed at peak mass)^alpha, with a scatter sigma in log star mass. Grid: alpha 0, 0.5, 1; sigma 0.05, 0.15, 0.25, 0.35, 0.5 (its true size after matching is measured and used); share q of orphans matched 0, 0.5, 1. No host is reweighted, so no odd halos are picked. Lone rule, survey losses and noise are applied anew each time.
2. **Gas.** Simba's halos against UM's halos of equal rank in number (both boxes have nearly one cosmology): the ratio of light at 60 to 300 kpc and of mass inside a companion's distance is Simba's gas effect, g = 1. The strength g is the knob.
3. **Cosmology.** sigma_8, by an analytic halo mass function at fixed number of halos, with concentration going as sigma_8.
4. **Halo shape.** All concentrations times one factor.

**Ranges, fixed now** (middle, one error; hard limits):

| knob | range | from |
|---|---|---|
| alpha | 0.57 +- 0.25 (0 to 1) | Lehmann et al. 2017: 0.57 +0.20 -0.27 |
| sigma, dex, measurement noise included | 0.17 +- 0.05 (0.05 to 0.5) | the same: 0.17 +0.03 -0.05; about 0.2 in other work |
| q | anything from 0 to 1, no penalty | simulations differ by the whole of it |
| gas g | 0.5 +- 0.35 (0 to 1.5) | print: feedback takes about 10 per cent at these distances (Lange et al. 2021; Chaves-Montero et al. 2023 for TNG300); Simba is known to blow out more |
| sigma_8 | 0.811 +- 0.02 (box: 0.823) | Planck 2018 and its error with lensing surveys; 0.77 is worked out as the extreme |
| concentration factor | 1.00 +- 0.10 | spread of published relations |

## Main reading

Nine numbers (light, ln pull, ln number; three classes) and WFI10's errors. X1: best chi-square plus the penalties of the ranges, read for 9. X0: UM as it comes, no knob, for 9. Share explained = (X0 - X1) / (X0 - 9), between 0 and 1. Main pairing: KiDS light with DESI's own galaxies. The other three: KiDS with the fresh SDSS sky, DECADE with both.

| word | when |
|---|---|
| **THE SIMULATION EXPLAINS IT** | chance of X1 at least 0.05 in the main pairing and 0.01 in the other three, and a light deficit of 0.70 planted on a mock sky would still be noticed (chi-square up by 4 or more) |
| **A PART** (share given) | not that, share at least 0.3 in the main pairing |
| **DOES NOT** | share below 0.3 and chance below 0.01 |
| CANNOT TELL | all else, or the chances are good but the planted deficit is not noticed |

**FRAGILE** if a row changes the word: orphans all kept; no gas; Simba's gas in full; sigma's range doubled; speeds within 1000 km/s; speeds inside 150 kpc; common errors halved; no numbers (6 numbers); UM's own recipe as the middle with the knobs' effects added to it.

**Beside it, no penalty at all: ANY ASSIGNMENT.** alpha, sigma, q free over the whole grid: ONE ASSIGNMENT FITS if the chance for 6 is at least 0.05, NONE FITS if below 0.01, else CANNOT TELL. The same with g and sigma_8 free as well (4 left over).

## Simba: does one simulation with gas fit all three?

Simba's galaxies (100/h Mpc box) are put through the same program: star masses matched by number to DESI's (reading N, main, as for UM), and as they come (reading S). Light, speeds, numbers over UM's by class, with the box noise from 27 rooms left out in turn. Chi-square for 9 with that noise added. SIMBA FITS ALL THREE if the chance is at least 0.05, DOES NOT if below 0.01, else CANNOT TELL. A word needs the noise of the box below 0.15 on light and 0.25 on ln pull and ln number in at least two classes; else NO POWER.

## Orphans

Sky over box of net companions in rings 30 to 100, 100 to 200, 200 to 350, 350 to 500 kpc, by class, orphans kept and dropped. No word: is one share q right in all rings, or is it their placing?

## Checks, before the fit

(a) This lane's pair program on UM's own star masses gives WFI10's nine DESI speeds and numbers within 0.02; its light WFI7's within 0.02. (b) A mock sky made from one variant with another random draw (alpha 0.5, sigma 0.25, q 0.5, g 0.5) is found again: chance above 0.05, halo mass of each class within 0.05 dex, q within 0.25. (c) The planted deficit above. (d) Mutation: halo masses shuffled among UM's galaxies must be thrown out by the light. If (a) or (b) fails: NOT EVALUABLE until understood in the open.

## Already seen

All of WFI10, WFI13, WFI5, WFI7 and SBL1: UM's misfit 28.9 and 21.6 for 5; 0.3 dex of extra star-mass noise nearly mends it; Simba's light 0.80 +- 0.06 by number (0.86 0.85 0.69) and 0.73 (0.67 0.72 0.81); numbers round Simba's lone hosts against DESI's inside 100 kpc and round heavy hosts (WFI5: gaps of 0.04 and 0.21). Print: lensing is low by 20 to 40 per cent, or not at all in one 2026 paper. **Not known:** Simba's speeds; any abundance-matched variant; Simba's gas factor.

## Expected, written now

EXPLAINS 0.15, A PART 0.45, DOES NOT 0.15, CANNOT TELL 0.25. Any assignment: NONE FITS 0.55. Simba: FITS 0.2, DOES NOT 0.4, CANNOT TELL or NO POWER 0.4. Light gains most from gas (about 0.88), then from scatter for the heavy class.

## What may be said

EXPLAINS means "large enough within what simulations differ by", not "shown". Whatever the word, this is no point for the law: its needs from light and speeds (WFI10) are not touched.

Termination line: WFI15; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
