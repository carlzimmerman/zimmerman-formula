# CGL1 FROZEN CRITERIA: do crowded red galaxies hold the hot gas the law needs, and lonely ones less?

2026-12-22. Committed alone, before any script of this lane and before the pressure map was read at any of these lenses. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt graded separately, never pooled.
"Cold" always means cold dark energy.

## Question
RGX1 (origin 6e2e7a5662, post hoc part, repeated by a second program): red KiDS galaxies of log star mass 10.9 to 11.3 need more under rule 6 (the law's own halo, unscaled) the more neighbours they have. In star masses, 2-sigma ranges:

| | canonical | alt | stars of companions inside 250 kpc | **gas needed inside 250 kpc** (canonical / alt) |
|---|---|---|---|---|
| most crowded quarter | 7.94 [5.61, 10.50] | 6.92 [4.88, 9.36] | 0.89 | **6.05 [3.72, 8.61] / 5.03 [2.99, 7.47]** |
| lonelier half | 2.75 [1.81, 3.99] | 2.40 [1.54, 3.48] | 0 | **1.75 [0.81, 2.99] / 1.40 [0.54, 2.48]** |

Hot gas held up in the law's field must press outward with a known minimum force, whatever its temperature or metals. The Compton-y map measures that pressure. Is it there?

## Not blind to
GH3 (lonely, lighter KiDS lenses: nothing seen in the dust-cleaned map; the standard map is spoiled by the galaxies' own dust). HGR1 (published ACT stacks: 2.6 +- 1.9 and 3.7 +- 0.9 times the pressure of the average need at log 11.25 and 11.35, inside 700 kpc, no split by colour or
crowding; mean X-ray gas 0.91 star masses inside 250 kpc). **Seen for this lane before freezing:** the map's scatter at empty places near these lenses, and the expected signal of the needed gas (about 2 sigma if it ends at 250 kpc, 12 to 15 sigma if it runs to 700 kpc). No value at any lens.

## Data
- **Lenses:** RGX1's red lenses, its quarters of crowding made inside redshift slices of 0.05, its mass weights. Crowded = quarter 4. Lonely = quarters 1 and 2. Blue lenses in the same quarters are reported.
- **Map:** ACT DR6.02 Compton-y, dust-cleaned (`deproj_cib_1.0_10.7`): graded, because GH3 showed the standard one to be dust-ridden. The standard map is a stress row. Beam 1.6 arcmin. A place counts only if its pixel scatter exceeds 1.5e-6 (blank areas are not zero).
- **Measured:** mean y in rings 0-250, 250-500, 500-1000, 1000-2000 kpc (proper) per lens, less the mean of 3 empty-sky places per lens (0.5 to 2 degrees away, same redshift). Errors: RGX1's 40 sky patches, jackknife on lens minus empty.

## Model
Gas of f star masses inside 250 kpc with the X-ray shape (beta 0.37, core 10 kpc), carried on to an edge R_g and cut there; companions' stars as in the table; pressure from hydrostatic balance in the law's field of all baryons inside r, zero at the edge (the least pressure that holds the gas up).
Electron share of the pressure 0.52. Projected, smoothed with the beam, averaged over the same rings for each redshift and mass. Fitted: f, on all four rings, in two ways:
- **U:** no other source of pressure, so f is the most gas this shape allows.
- **C:** a free constant for all four rings (neighbours, zero level), so f counts only what is centred on the galaxy.

## Words, for the crowded quarter and the lonely half, per footing
- **SHORT:** fit U with the edge at 400 kpc (as far as the X-ray stacks see gas around such galaxies): f + 2 sigma lies below the lower end of the gas needed.
- **ENOUGH PRESSURE:** fit C with the edge at 700 kpc: f - 2 sigma lies above the lower end of the gas needed, and f is at least the gas needed. This is room, not proof: pressure outside 250 kpc and neighbours' gas help to make it.
- **CANNOT TELL** otherwise; say which side.
- **Contrast:** CROWDED HOLD MORE if f (C, 700) of the crowded quarter exceeds that of the lonely half by 3 sigma; KEEPS PACE WITH THE NEED if the difference is also within 2 sigma of the difference needed; NO DIFFERENCE SEEN below 2 sigma.
- **FRAGILE** if a stress row changes a word. **NOT EVALUABLE** if a known answer or twin fails.

## Known answers and twins (first, no lens value printed)
- KA1 the model's pressure integral equals one third of the gas's weight times radius (virial balance) to 1 per cent. KA2 a planted beam-sized source of known strength at 200 empty places comes back to 3 per cent on average ring by ring.
- KA3 empty places treated as lenses: no signal (p > 0.01). KA4 RGX1's 226 X-ray hosts show pressure at 5 sigma or more.
- **Twin E:** the needed gas with the edge at 700 kpc added to empty places: crowded must read ENOUGH PRESSURE. **Twin S:** gas of 0.5 star masses to 400 kpc added: must read SHORT. If twin S does not bite for the lonely half, the lonely half can only read ENOUGH PRESSURE or CANNOT TELL, and this is said.
- Expected errors on f for both groups are printed before the unsealing.

## Stress rows
Standard map; beta 0.43 and 0.50; edges 400 and 1000 for ENOUGH, 300 for SHORT; X-ray hosts removed; no mass weights; beam 1.5 and 1.7 arcmin; lenses below z 0.3 only; one half of the sky at a time.

## Reported, no word
y in each ring for all four quarters, red and blue; f for edges 250, 400, 700, 1000; the edge at which the needed gas would just be allowed; the crowded-to-lonely ratio of pressure; a shuffle of crowding (200 draws).

## Expectation, written before the run
Crowded: ENOUGH PRESSURE 50 per cent, CANNOT TELL 35, SHORT 15. Lonely: CANNOT TELL 70. Contrast: CROWDED HOLD MORE 70. Standard cosmology also expects more pressure around crowded galaxies, so the contrast favours neither side.

## After the run
A separate agent repeats the ring values and the word from the map with its own code, without seeing any number.
