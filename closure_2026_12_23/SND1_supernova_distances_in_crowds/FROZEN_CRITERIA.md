# SND1 frozen criteria: do supernovae back the distances under the crowded-disc slope?

2026-12-23. Committed alone, before any supernova brightness is set beside crowding or beside the listed distances. TEST lane. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. No download.

## 1. Why
KMP3 and KMP3W: 5,309 fresh radio discs turn slower in crowded places. The weak point is distance. FASHI's listed distances come from a model of cosmic streams (Cosmicflows-3); plain cz/70 gives a smaller slope, and the lone discs then miss 3 errors. Neither set was known to be right. A supernova's distance owes nothing to redshift, to line widths or to galaxy masses.

## 2. What is on disk
- Pantheon+ (`real_research/data_cache/PantheonPlusSH0ES.dat`), one row per supernova: 296 between 20 and 120 Mpc by redshift and 10 degrees off the Milky Way's plane.
- r = log10(supernova distance / cz distance), zero point free. y = log10(1 + big galaxies within 8 Mpc over the discs' mean), at cz/70, host left out. r_L = middle of log10(listed distance x 70 / cz) of FASHI's sources within 6 Mpc of the same place; 224 supernovae have one.
- Known before reading: r_L climbs with y by 0.019 dex per unit at the supernovae and 0.023 at the discs. The discs' slopes against the distances put in (`snd1_discs_*.out`): all discs are wiped out if true distances fall with y by **t = -0.0445** dex per unit, the lone at -0.026, line shape and size out at -0.034.
- Two simulated universes with real motions give t = +0.006 and +0.005, 0.006 from sky to sky (`snd1_mock_*.out`).

## 3. Numbers
Weighted by the listed errors; distance terms (log D and its square) taken out; misses pulled in at 3 spreads; error = the larger of whole 40 Mpc cubes and shuffles.
- **beta** = slope of r on r_L. 1 = the stream model is right, 0 = plain redshift is right. Expected error 0.12.
- **t** = slope of r on y. Expected error 0.012.
- **beta and leftover t'** = both fitted together.

## 4. Words
| | word |
|---|---|
| beta within 2 errors of 1 and at least 3 above 0 | **STREAMS RIGHT** |
| beta within 2 errors of 0 and at least 3 below 1 | **PLAIN REDSHIFT RIGHT** |
| at least 3 errors from both, between them | **IN BETWEEN** |
| else | **CANNOT TELL** |

| | word |
|---|---|
| t at least 3 errors above -0.0445 | **DISTANCES DO NOT MAKE THE SLOPE** |
| t within 2 errors of -0.0445 and at least 3 below 0 | **DISTANCES CAN MAKE THE SLOPE** |
| else | **CANNOT TELL** |

**The disc slopes on distances the supernovae back:** each disc at cz/70 x 10^(beta x r_L), read off `snd1_discs_*.json` by straight lines between b = 0, 0.5, 1, 1.5, with beta's error added. For all, lone, and shape-and-size-out: **HOLDS** if at least 3 errors below 0 and t' is within 2 errors of 0; else **not shown**. **STRICT** is added if it still passes with 1.9, 2.0 or 1.7 times the error of t' added too.

**FRAGILE** (for the first word) if in one voting row STREAMS RIGHT falls under 2 errors above 0 or over 3 errors from 1; mirror for PLAIN REDSHIFT RIGHT. Voting rows: beyond 40 Mpc; no Cepheid hosts; 20 degrees off the plane; host mass as a term; nothing pulled in; **supernovae seen after mid 2015** (the stream model was made from distances before that, a few hundred supernovae among them).

Information only: the other stream model that Pantheon+ itself uses (2M++), alone and beside r_L; rows of t; residuals by thirds of y.

## 5. What it cannot do
It does not test star masses, widths or anything else about the discs. It moves no gate word and is no evidence for the law: ordinary halos expect a slope of this sign. Limits: r_L is a middle over 6 Mpc, so streams inside groups are not tested; host galaxies of supernovae are not the discs.

## 6. Second program
A writer who has seen nothing of this works from `second_program/PAGE.md`, started before the first reading. No number goes into a commit message until both are done. If two words differ, that word is CANNOT TELL.

Guess, written first: STREAMS RIGHT 0.60, IN BETWEEN 0.15, CANNOT TELL 0.20, PLAIN REDSHIFT RIGHT 0.05. DISTANCES DO NOT MAKE THE SLOPE 0.70, CANNOT TELL 0.27, CAN 0.03.

Termination line: SND1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
