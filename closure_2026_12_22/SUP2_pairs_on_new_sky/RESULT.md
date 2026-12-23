# SUP2 result (FULL reading): two galaxies on new sky pull like the two added up; no shortfall

2026-12-23, 02:45. This is the reading that stands: all 607 patches of DECADE are in, 67.5 million sources. It replaces the early reading of 23:00 on 22 December (70 per cent of the information), kept beside it below. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

## What this can and cannot judge
- **Form B as adopted is NOT judged.** Its law ends at 81 to 110 kpc (rule 6), inside nearly all rings used here. It asks for 1 if each galaxy keeps its own edge.
- The forecast "0.77" is for a law of ordinary matter with **neither an edge nor an outside pull**.
- A law with an outside pull of about 0.04 a0 asks for 0.92 and ordinary halos for 0.96. No pair test in reach separates these two.

## In plain words
- We weighed close pairs of lone galaxies by the light they bend, and compared each pair with two single galaxies of the same kind added up.
- On the new sky the pair gives 1.11 +- 0.30 times the sum. Alone that cannot tell anything. A second program, written apart, gives 1.24 +- 0.24.
- With nearer pairs from SDSS and the old sky: **1.13 +- 0.13**. It leans to plain adding up. The shortfall that would have been the prize is not there.
- The clearest result is about **single** galaxies. A law of seen matter that never ends would make them bend light far out more than they do, on both skies. To rescue it the surroundings must pull about twice as hard as seen matter can.

## Pairs and groups (canonical / alt where they differ)

| | systems | Q = system over sum | early | law, no edge | halos | word |
|---|---|---|---|---|---|---|
| DECADE pairs, DESI redshifts | 3,957 | 1.111 +- 0.301 | 1.224 +- 0.281 | 0.77 | 0.96 | CANNOT TELL |
| DECADE pairs, SDSS redshifts | 462 | 1.051 +- 0.271 | 0.42 +- 0.53 | 0.77 | 0.96 | CANNOT TELL |
| KiDS pairs (SUP1, already known) | 2,399 | 1.174 +- 0.174 | same | 0.77 | 0.96 | |
| **all pairs joined** (frozen number, A1) | 6,818 | **1.133 +- 0.132** | 1.133 +- 0.143 | 0.77 | 0.96 | **LEANS TO ADDING UP** (2.8 errors), not fragile (3 of 9 rows lose the word) |
| joined without SDSS | 6,356 | 1.158 +- 0.151 | 1.188 +- 0.148 | 0.77 | 0.96 | LEANS TO ADDING UP (2.6 errors), not fragile |
| new sky only | 4,419 | 1.078 +- 0.201 | 1.05 +- 0.25 | 0.77 | 0.96 | CANNOT TELL |
| groups of three or more, KiDS + DECADE | 561 | 1.26 +- 0.38 | 1.39 +- 0.35 | 0.66 | 0.95 | **CANNOT TELL** (the early word LEANS TO ADDING UP is gone) |
| **blind program, DECADE pairs** | 3,874 | **1.235 +- 0.226** (jackknife 0.243) | 1.247 +- 0.239 | | | CANNOT TELL |

**One number for everything:** lambda = -0.97 +- 0.62 (0 = adds up as halos do, 1 = falls short as the law without an edge asks). By the frozen rule: **CLOSED AGAINST WHOLE-FIELD LAWS**, both footings. Read it soberly:
- it means only laws with neither an edge nor an outside pull, 3.2 errors away, just over the line;
- the value lies 1.6 errors on the far side of the halos, and that helps the exclusion;
- the pairs alone do not reach that word (2.8 errors);
- against the same law with hot gas added it is OPEN (2.4 errors);
- against a law with an outside pull the pairs are 1.6 errors off: not excluded.

## Single galaxies (S1 and S2, addenda A4 to A6)

| | canonical | alt |
|---|---|---|
| law without edge or outside pull, KiDS | p 1.4e-5 | p 8e-6 |
| same, DECADE | p 1.2e-3 (early 6e-5) | p 1.2e-3 (early 5e-5) |
| **word on each sky** | **FALLS OFF TOO FAST FOR SUCH A LAW** | same |
| outside pull needed, KiDS | 0.042 +- 0.007 a0 | 0.040 +- 0.005 |
| outside pull needed, DECADE | 0.039 +- 0.007 | 0.034 +- 0.007 |
| **joined** | **0.041 +- 0.005** (early 0.044) | **0.038 +- 0.004** (early 0.041) |
| supplied by stars and gas, with the hot gas of groups | 0.020 | 0.018 |
| supplied by all ordinary matter there is | 0.030 | 0.027 |
| **word** | **SEEN MATTER CANNOT SUPPLY IT** (4.5 errors) | same (4.7 errors) |

- The word holds in every row on canonical. On alt one row falls just short (rings beyond 160 kpc, 2.97 errors, OPEN) and one goes further.
- If all ordinary matter counts, seen or not, the gap is 2.3 / 2.5 errors: strained, not excluded.
- The law with a free outside pull fits KiDS well (p 0.9) and DECADE only just (p 0.07 / 0.08).
- The blind program's own rings on DECADE give the same (written after the early reading, for information): p 7e-8 / 6e-8, outside pull 0.043 (0.037 to 0.051) / 0.039 (0.034 to 0.046).
- The supply comes from a simulated universe with ordinary halos. If the law gathers galaxies otherwise, it changes. That is the weak place.
- A signal that ends is what ordinary dark matter gives, and also what any law with an edge gives. This does not choose between them.
- It was not blind: KiDS singles were known when the test was written. DECADE's were known by ring for part of the sky; no fit had been made.
- It fits what the record already says: no law of seen matter alone survives the lensing of galaxies (WFI4 to WFI8).

## How far to trust it
- All checks frozen for this lane passed before the reading (`reading_full/*_checks.out`, committed first). An older check that SUP1 had replaced missed its line; a test on single galaxies shows that was chance (`DEPARTURES.md`, D11).
- The two readings are not independent: the early one is 70 per cent of this one.
- Both programs agree galaxy by galaxy (`sup2_compare_each.out`). The second program's author had seen SUP1's old number and the KiDS group number, so it is not fully blind. It shares the lens catalogue and the shapes. With its number for DECADE in place of mine the joined pairs would read 1.16 +- 0.13, 3.1 errors above the law without an edge; the milder word is kept, as frozen.
- The error on DECADE alone is 0.30, not the 0.18 forecast before, and it did not shrink with more sky. A jackknife over 20 patches is itself uncertain by about a sixth. The lambda word is close enough to its line for that to matter.
- On the new sky red pairs read 1.42 +- 0.21 and the others 0.49 +- 0.35, 2.3 errors apart; with the old sky 1.24 +- 0.14 and 0.84 +- 0.27, 1.3 apart. Nine rows were looked at, so this is not a finding.
- WGH2, another lane on much the same galaxies, weighs lone pairs at 0.88 +- 0.11 of the simulated halos, while lone singles weigh about 0.66 (WFI7). So Q above 1 comes from light singles, not heavy pairs. It is not independent support.

What departed from the plan: `DEPARTURES.md`. Numbers: `reading_full/sup2_join.out`, `reading_full/sup2_singles_full.out`, `blind_repeat/final_real.out`; the early ones in `reading_early/` and `blind_repeat/final_early.out`.
