# TLT2 result: a disc that is not round softens AGC 114905's miss, it does not remove it

2026-12-23. Criteria f5374afb21, committed alone first. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled.

## The word

**By the frozen line: FAILS on both sources, on both footings.** So gate G10c stays as FTC1's card has it: the class strained, this one galaxy failing.

**That word is FRAGILE for one of the two sources.** It leans on an error I froze too small (below). With that error computed from the data's own noise:

| how round is the gas disc? | frozen line | error computed, best case for the data | error from the team's own speed errors |
|---|---|---|---|
| as nearby gas discs (0.017 +- 0.020 out of round) | FAILS 4.39 / 4.61 | FAILS 4.05 / 4.21 | FAILS 3.62 / 3.75 |
| as the stars of dwarf galaxies (0.10 +- 0.05) | FAILS 3.40 / 3.56 | **STRAINED 2.41 / 2.49** | MEETS 1.54 / 1.59 |

(Numbers of errors below the line, canonical / alt. The second and third columns were made after the first was read: **no vote**.) On FTC1's card the same galaxy stood at 4.87 / 5.16.

**In plain words:** this galaxy's miss hangs on one thing nobody has measured, how round its gas disc is. If it is as round as the gas discs we know, the law misses it. If it is as uneven as dwarf galaxies are in starlight, the miss is about 2.4 errors. The gas source is the direct one, and it is the less favourable one, so it stands on the card.

## Why the frozen error was too small

I took 5 degrees for the tilt read from the gas motions, from the spread of the team's own fits (30 to 37 degrees). That spread is how much one set of data moves with the start and the mask; it is not its error. The team itself calls this method not particularly robust.

`tlt2_after.py` puts the galaxy's real beam (41 independent beams in the disc), noise and speed curve in, and fits 400 mock maps each time:
- With the data's own noise only, the best case, the tilt is good to 6 degrees at 32. An uneven disc at 15 degrees is read at 30 or more in 11 per cent of the maps; at 19 degrees in 17 per cent.
- With the errors the team prints for its five speeds, the motions say nothing about the tilt (+- 53 degrees).

## What it would take

- Form B needs a tilt near 20 degrees. The disc then has to be about 0.10 out of round.
- **It helps ordinary halos no less and no more:** they need 15 degrees, or 10.4 for the usual amount of stars (the team's own fits). As uneven as dwarfs' stars, those have a chance of 0.5 and 0.1 per cent in the best case for the data. This galaxy does not separate the theories.
- **What decides it:** the roundness of this gas disc (a deeper gas map: the third wave round the ring, about 0.4 km/s, has to be seen), or a second and third disc of this kind resolved as well as this one. Not one more tilt from the outline.

## Checks

- Known answers: outline formula within 0.14 per cent of 400,000 points; loop formula within 0.005 of an integrated orbit; round mock discs at 32 and 16 degrees come back; speeds read off the figure agree with the text.
- **Known answer (a) fails by its letter:** a round disc gives 4.46 / 4.72, the card 4.87 / 5.16, allowed 0.3 apart. This program is kinder by 0.4 errors, so no FAILS here can come from it (DEPARTURES D1).
- Sabotage: the round disc does not meet the line, exit 1.
- **No blind second program.** The card's word does not move, so none was spent.

## What this is not

Not a measurement of the disc's shape. Not a rescue of the class (G10c's other half stays strained). The elongated-disc idea is published (arXiv:2112.00017; Banik et al. 2022, arXiv:2204.06569); only the number of errors is ours.

Files: `tlt2.py/.out/.json`, `tlt2_after.py/.out/.json`, `tlt2_MUTATE.out`, `DEPARTURES.md`.

Termination line: TLT2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
