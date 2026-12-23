# ENV3 final word: ENDING C. The photometric lens list of gate G11a cannot decide between theories, and no further lane is run on it

2026-12-22. Both programs and the comparison are in. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Rules: `FROZEN_CRITERIA.md` (c0d8687947, committed alone before any program). Main program: `RESULT.md`. Blind program: `second_program/REPORT.md`.

## In plain words
We made a sky, picked "lonely" galaxies in it by the list's own rule, and asked whether the light bent round them comes out as measured. If it had, four theories could have been graded fairly. It did not come out safely. The made sky holds about 1.6 times too much matter round galaxies, for a reason we do not know, and the two programs do not agree on what the rule takes away far from the galaxies. So no theory, ours or a rival, wins or loses anything here.

## The two programs side by side

| step | main | blind | together |
|---|---|---|---|
| share passing the rule (real 0.267, 0.350, 0.413, 0.473) | 0.227, 0.320, 0.379, 0.436 | 0.268, 0.362, 0.428, 0.490 | hold |
| satellites, list / all (real 0.223 / 0.313) | 0.233 / 0.302 | 0.244 / 0.304 | hold |
| one factor on the surroundings, floor 0.6 | 0.611 +- 0.026 | 0.637 +- 0.030 | GOOD AFTER ONE NUMBER, by a hair |
| predicted less measured list beyond 1.1 Mpc, Msun/pc^2 | +0.16 +- 0.09 | +0.47 +- 0.07 | **do not agree** |
| is the rule understood? | UNDERSTOOD | NOT UNDERSTOOD | does not count, so ending C |

Grades, line 73.68, printed for the record. **They carry no weight**, since section 6 is not passed:

| theory | main, canonical / alt | blind, canonical / alt |
|---|---|---|
| ordinary halos | 84.7 | 125.1 |
| law alone | 141.2 / 160.1 | 223.1 / 244.6 |
| larger of law and halo | 197.6 / 237.9 | 294.4 / 342.7 |
| form B | 69.1 / 71.1 | not done |

## Why they differ (`env3_compare.py`, after both had reported; gives no word)
Both skies agree on galaxies in general: beyond 1.1 Mpc 2.9 and 2.7 Msun/pc^2 without any factor. They differ on the lonely ones: 1.2 in the main sky, about 1.6 in the blind one. The main program lets 0.03 to 0.04 fewer galaxies through the rule than the real sky does. That is inside the line, but it is the same way in all four bins, and a stricter rule makes a lonelier list. When its list takes in as many more galaxies as the real share asks for:

| where the added galaxies stand | beyond 1.1 Mpc | word it would give |
|---|---|---|
| nowhere, as run | +0.16 (1.7 errors) | UNDERSTOOD |
| a quarter of the way to an average galaxy that fails the rule | +0.20 (2.2) | CANNOT TELL |
| half way | +0.24 (2.6) | CANNOT TELL |
| three quarters | +0.28 (3.0) | NOT UNDERSTOOD |
| all the way | +0.32 (3.5) | NOT UNDERSTOOD |

So the main program's favourable word does not survive its own small mismatch. This explains part of the difference, up to about half of it; the rest is not explained. The two also count matter outside halos differently (10.87 and 6.4 times the light hosts).

## Form B's 69.1 / 71.1 must not be quoted as a pass
- It comes from one program, and the blind one has no number for it.
- It needs section 6, which does not hold.
- With form B's own lens term, all galaxies together ask for a factor of 0.576 / 0.574, below the floor of 0.6: by the lane's own rule its sky is not good enough.
- With the blind program's factor it reads 73.2 / 75.8.
- With satellites not cut it reads 93.1 / 100.6.

The gate's word for form B stays as it is on the card.

## Disclosures
- The main program saw the blind program's headline numbers in a list of commits before it ran sections 6 and 7. Its programs were already written and were committed unchanged before their first run (D31, D33).
- Its control for halos seen off-centre failed several times and led to a real fault in its table, mended after section 5 had been read once (word the same before and after). The line was not moved, but the way small halos are tested was changed after a failure (D28, D29).
- In the blind program, taking random points off the sky gives a factor of 0.573, which would read NOT GOOD ENOUGH. The ending is C on that road too.

## What stays
- **Ending C, as fixed beforehand: no further lane on this photometric list.** A fair test needs lenses whose company is known by measured redshifts.
- Most of what bends light far from these "lonely" galaxies is their company. ENV2 said so by a simpler way; both programs here say it again.
- Open: why the simulation's galaxies carry about 1.6 times the surroundings the sky shows. WFI7 finds the same kind of surplus with the same simulation round galaxies with measured redshifts (sky over simulation about 0.6 to 0.85).

Earlier lanes on the same list, on which this one stands: CFG502 to CFG504, CFG506, CFG519, CFG520, CFG529, KSI1, KSY1, HFG1, KIL1, ENV1, ENV2.
