# SUP2 result (EARLY reading): two galaxies on new sky pull like the two added up; no shortfall seen

2026-12-22, 23:15. **EARLY:** made by the frozen 23:00 rule (addendum A3) with 70 per cent of the information on disk (86 per cent for the DESI pairs). The survey's server has been full since 21:25. **When the sky is complete the full reading replaces this one, whatever it says.** Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

## What this can and cannot judge
- **Form B as adopted is NOT judged.** Its law ends at 81 to 110 kpc (rule 6), inside nearly all rings used here. It asks for 1 if each galaxy keeps its own edge.
- The forecast "0.77" is for a law of ordinary matter with **neither an edge nor an outside pull**.
- A law with an outside pull of about 0.04 a0 asks for 0.92 and ordinary halos for 0.96. No pair test in reach separates these two.

## In plain words
- We weighed close pairs of lone galaxies by the light they bend, and compared each pair with two single galaxies of the same kind added up.
- On fresh sky the pair gives 1.22 +- 0.28 times the sum. Alone that cannot tell anything. A second program, written apart, gives 1.25 +- 0.24.
- Together with the old sky: 1.13 +- 0.14. It leans to plain adding up. The shortfall that would have been the prize is not there.
- The clearest result is about **single** galaxies. A law of seen matter that never ends would make them bend light far out more than they do, on both skies. To rescue it the surroundings must pull about twice as hard as seen matter can.

## Pairs and groups (canonical / alt where they differ)

| | systems | Q = system over sum | law, no edge | halos | word |
|---|---|---|---|---|---|
| DECADE pairs, DESI redshifts | 3,433 | 1.224 +- 0.281 | 0.77 | 0.96 | CANNOT TELL |
| DECADE pairs, SDSS redshifts | 90 | 0.42 +- 0.53 | 0.77 | 0.96 | CANNOT TELL |
| KiDS pairs (SUP1, already known) | 2,399 | 1.174 +- 0.174 | 0.77 | 0.96 | |
| **all pairs joined** (frozen number, A1) | 5,922 | **1.133 +- 0.143** | 0.77 | 0.96 | **LEANS TO ADDING UP**, FRAGILE on canonical (6 of 9 rows lose the word), not on alt (4 of 9) |
| joined without SDSS | 5,832 | 1.188 +- 0.148 | 0.77 | 0.96 | LEANS TO ADDING UP |
| new sky only | 3,523 | 1.05 +- 0.25 | 0.77 | 0.96 | CANNOT TELL |
| groups of three or more, KiDS + DECADE | 504 | 1.39 +- 0.35 | 0.66 | 0.95 | LEANS TO ADDING UP, FRAGILE |
| **blind program, DECADE pairs** | 3,314 | **1.247 +- 0.239** (jackknife 0.264) | | | |

**One number for everything:** lambda = -1.10 +- 0.65 (0 = adds up as halos do, 1 = falls short as the law without an edge asks). By the frozen rule: **CLOSED AGAINST WHOLE-FIELD LAWS**, both footings. Read it soberly:
- it means only laws with neither an edge nor an outside pull, 3.2 errors away;
- the value lies 1.7 errors on the far side of the halos, and that helps the exclusion;
- against the same law with hot gas added it is OPEN (2.6 errors);
- against a law with an outside pull the pairs are 1.5 errors off: not excluded.

## Single galaxies (S1 and S2, addenda A4 to A6)

| | canonical | alt |
|---|---|---|
| law without edge or outside pull, KiDS | p 1.4e-5 | p 8e-6 |
| same, DECADE | p 6e-5 | p 5e-5 |
| **word on each sky** | **FALLS OFF TOO FAST FOR SUCH A LAW** | same |
| outside pull needed, KiDS | 0.042 +- 0.007 a0 | 0.040 +- 0.005 |
| outside pull needed, DECADE | 0.049 +- 0.010 | 0.045 +- 0.009 |
| **joined** | **0.044 +- 0.006** | **0.041 +- 0.005** |
| supplied by stars and gas, with the hot gas of groups | 0.020 | 0.018 |
| supplied by all ordinary matter there is | 0.030 | 0.027 |
| **word** | **SEEN MATTER CANNOT SUPPLY IT** (4.4 errors) | same (5.0 errors) |

- The word holds in every row (free or fixed scale, outer rings only, far sources only, surroundings added); one row on alt goes further.
- If all ordinary matter counts, seen or not, the gap is 2.6 / 3.0 errors: strained, not excluded.
- The blind program's own rings on DECADE give the same (after the reading, for information): p 3e-4, outside pull 0.038 +- 0.006 / 0.034 +- 0.006.
- The supply comes from a simulated universe with ordinary halos. If the law gathers galaxies otherwise, it changes. That is the weak place.
- A signal that ends is what ordinary dark matter gives, and also what any law with an edge gives. This does not choose between them.
- It was not blind: KiDS singles were known when the test was written. DECADE's were known by ring for part of the sky; no fit had been made.
- It fits what the record already says: no law of seen matter alone survives the lensing of galaxies (WFI4 to WFI8).

## How far to trust it
- All frozen checks passed before the reading (`reading_early/*_checks.out`, committed first): planted values come back; cross shear is clean; ten random patches hold exactly the server's rows; SUP1's own result comes back exactly.
- Both programs agree galaxy by galaxy (correlation 0.999, `sup2_compare_each.out`). The second program's author had seen SUP1's old number and the KiDS group number, so it is not fully blind. It shares the lens catalogue and the shapes.
- The error on DECADE alone is 0.28, not the 0.18 forecast before.
- On DECADE, red pairs read 1.55 +- 0.28 and the others 0.70 +- 0.39; the 513 southern pairs 0.50 +- 0.20 and the northern 1.35 +- 0.32. Eleven rows were looked at; no word rests on them.
- The SDSS part is small (90 of 487 pairs) and low. A deeper cut of it has 50 pairs and reads -0.13 +- 0.40.

What departed from the plan: `DEPARTURES.md`. Numbers: `reading_early/sup2_join.out`, `reading_early/sup2_singles_early.out`, `blind_repeat/final_early.out`.
