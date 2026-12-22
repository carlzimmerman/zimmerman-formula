# CGL2 FROZEN CRITERIA: do crowded red galaxies shine in X-rays as the hot gas the law needs would shine?

2026-12-22. Committed alone, before any photon at a galaxy was counted. TEST lane: information only, adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## Why
CGL1 (ACT pressure map) left a hiding place: gas that ends within 400 to 450 kpc. X-ray light goes as density squared, so it is bright exactly there. A model of standard cosmology is used nowhere: only stars, gas, the law's field and atomic physics.

## Known before (nothing here is blind to it)
- HGR1: red galaxies of log star mass 11.1 shine 6.2e40 erg/s (0.5 to 2 keV) on average, which is 0.91 star masses of gas at 0.25 keV and 0.3 solar. If all of that came from the most crowded quarter, its gas would be about 1.8.
- CGL1: the pressure of the crowded quarter allows at most 3.2 star masses to 700 kpc.
- Seen so far in this lane: the response, the gas model, and forecasts with a made-up background of 3e-3 counts/s/arcmin2. No tile of the galaxies was opened except one old one for its header.

## Question and numbers needed (as CGL1; gas inside 250 kpc in star masses, canonical / alt)
crowded quarter 6.05 [3.72, 8.61] / 5.03 [2.99, 7.47], companions' stars 0.89; lonelier half 1.75 [0.81, 2.99] / 1.40 [0.54, 2.48], companions 0. Same red galaxies (log star mass 10.9 to 11.3, u - r > 2.2), quarters of crowding, mass weights and 40 patches as CGL1.

## Data
eRASS1 DR1 sky tiles, 0.6 to 2.3 keV events and vignetted exposure maps: 148 tiles with 30 or more galaxies (about 83 % of the sample), NASA's copy (same bytes as MPE's), 106 of them on disk from RAW13. Each place is read in the tile whose centre is nearest.

## Measurement
1. Counts inside 250 kpc (projected, proper) and in rings 250-500, 500-1000, 1000-2000 kpc; exposure at sampled points of each ring.
2. Zero level: **20 empty places per galaxy**, 0.5 to 2 degrees away, same ring sizes, on tiles with exposure; background rate = their summed counts over summed exposure times area. (CGL1's lesson: 3 were too few.)
3. X = weighted sum of counts less background. Error: jackknife over the patches of X over the counts expected for f = 3.

## Model
Gas of f star masses inside 250 kpc, density (1 + (r / 10 kpc)^2)^(-1.5 beta), beta 0.37, cut at an edge, held up by its own pressure in the law's field (CGL1's gas()); so its temperature follows (about 0.3 keV). Photons from the AtomDB table on disk, 0.3 solar (Anders and Grevesse), absorption 3e20, the camera response from one DR1 source file, on-axis area 1237 cm2 (RAW13), beam with half its light inside 15 arcsec. Counts to f by matching the weighted sum; range = X +- 2 sigma.
**All light is given to the gas.** Black holes, binaries, satellites and clumps only add light, so an upper end is safe and a lower end is not.

## Words, per footing and group
Let U be the upper 2-sigma end of f. For the crowded quarter U is the larger of two: zero from the empty places, and zero from the lonely galaxies.
- **SHORT**: edge 250 kpc (least light), U below the lower end of the need at 0.3 **and** at 0.1 solar.
- **SHORT UNLESS METAL-POOR**: only at 0.3 solar.
- **SHORT UNLESS IT STOPS EARLY**: only with the edge at 700 kpc, 0.3 solar.
- **ROOM, NOT PROOF**: edge 250, 0.3 solar: lower 2-sigma end above the lower end of the need and U at or above the need. The light could be black holes, so this never proves gas.
- **CANNOT TELL**: anything else.
Always said with it: what gas could still be darker (spread evenly to 250 kpc with 0.1 solar; no metals at all; gas not held up by its heat), with its own U.
**Contrast** (edge 250, 0.3 solar): D = f crowded less f lonely. CROWDED SHINE MORE if D > 3 sigma, else NO CLEAR DIFFERENCE. Against the need, 4.30 +- 1.34 / 3.63 +- 1.22: GROWS TOO LITTLE if it falls short by more than 2 combined sigma, KEEPS PACE if within 2.
**FRAGILE** if a stress row moves the word between a SHORT word and ROOM or CANNOT TELL.

## Controls (before any galaxy is read)
- **KA1** emission: light of 0.91 star masses at 0.25 keV by this code against HGR1's, 5 %.
- **KA2** known clusters of the eRASS1 catalogue inside these tiles (z 0.08 to 0.5, more than 50 counts): counts inside R500 against those expected from the catalogue's 0.5 to 2 keV light: median ratio within 15 %.
- **KA3** empty places as galaxies: X within 2 sigma of zero for both groups.
- **KA4** ring exposure by sampling against the full pixel sum at 200 places: mean within 1 %.
- **KA5** the 226 X-ray hosts of RGX1: at least 5 sigma.
- **Twin R**: the needed gas (edge 250, 0.3 solar) sent as Poisson counts to empty places, crowded quarter: must read ROOM, NOT PROOF. **Twin S**: one star mass sent there: must read a SHORT word. For the lonely half both are run and what it can reach is stated.
If KA1 to KA5 or a crowded twin fails: NOT EVALUABLE until the cause is found and written in DEPARTURES.md.

## Stress rows
1 solar; beta 0.30, 0.43; one temperature of 0.15 and 0.25 keV; absorption 0 and 6e20; area x 0.9 and x 1.1; no beam; X-ray hosts removed; no mass weights; bright places (chance below 1e-6) removed from both galaxies and empties; z below and above 0.2; north and south; each half of the empties; zero from each galaxy's own 1 to 2 Mpc ring.

## Reported, no word
Counts and mean light per ring for all four quarters, red and blue; f for edges 250, 400, 700; the darkest gas; blind repeat by a separate agent with its own code.

## Expectation
Crowded: a SHORT word 75 per cent (SHORT 35, UNLESS METAL-POOR 40), CANNOT TELL 15, ROOM 10. Lonely: CANNOT TELL 60, UNLESS IT STOPS EARLY 25. Contrast CROWDED SHINE MORE 85, GROWS TOO LITTLE 55.
Standard cosmology expects brighter gas in crowded places as well; no outcome here favours it over form B or the reverse.
