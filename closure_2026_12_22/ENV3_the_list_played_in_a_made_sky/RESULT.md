# ENV3 result: ENDING C for the lane (this list cannot decide). This program alone reads ending A: GOOD AFTER ONE NUMBER, RULE UNDERSTOOD, form B MEETS THE LINE. The blind second program reads RULE NOT UNDERSTOOD, and words count only if both agree (criteria, section 9).

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED; the two footings are never pooled. Rules: `FROZEN_CRITERIA.md` (c0d8687947). Choices and faults: `DEPARTURES.md`.

## In plain words

We made a sky in the computer and picked lone galaxies in it the way the real list does. Then we asked if the light bent round them comes out as in the real sky.

The made sky picks the right share of galaxies and the right share of satellites. But it holds too much matter around galaxies. The real sky shows only 0.61 of it. The rules allowed one such number, down to 0.60. So the sky passes by a hair.

With that number, this program predicts the real list well, within 2 errors at every distance. The second program, written blind, does not: beyond 1.1 Mpc it is off by about 7 errors. The two do not agree, so this word does not count.

Then the four theories. Ordinary halos, the law alone and the larger of the two miss the line. Form B passes, but only just, and only in this program. When form B is asked to explain all galaxies as well, it needs a number of 0.58, below the allowed 0.60. So its pass is not safe, and nobody should claim it.

What stays: the list changes the grades a lot, and we do not know its surroundings well enough to choose a theory with it.

## Section 5: is the made sky good enough?

| check | made | real | line | word |
|---|---|---|---|---|
| share that passes, bins 1 to 4 | 0.227, 0.320, 0.379, 0.436 | 0.267, 0.350, 0.413, 0.473 | 0.05 | pass |
| satellites, list | 0.233 | 0.223 | 0.05 | pass |
| satellites, all | 0.302 | 0.313 | 0.05 | pass |

| ALL galaxies, measured over made | 0.05 to 0.4 Mpc | 0.4 to 1.1 | 1.1 to 2.6 |
|---|---|---|---|
| as made | 0.836 +- 0.027 | 0.707 +- 0.025 | 0.606 +- 0.037 |
| surroundings times A = 0.611 +- 0.026 | 0.967 +- 0.031 | 1.038 +- 0.036 | 0.964 +- 0.059 |

Word: **GOOD AFTER ONE NUMBER**, 0.4 errors above the floor of 0.6. Another fair way to set A gives 0.599, which would fail (`env3_edge.out`).

## Section 6: is the rule understood?

| Msun/pc^2 | predicted list | measured list | difference | errors |
|---|---|---|---|---|
| 0.05 to 0.4 Mpc | 8.92 | 9.15 | -0.23 +- 0.26 | 0.9 |
| 0.4 to 1.1 | 2.86 | 2.77 | +0.10 +- 0.10 | 0.9 |
| 1.1 to 2.6 | 0.77 | 0.61 | +0.16 +- 0.09 | 1.7 |

Word of this program: **RULE UNDERSTOOD**. Rows: satellites not cut, and both concentrations, the same. Matter outside halos left out: NOT UNDERSTOOD (3.2 errors in the outer range). No factor: NOT UNDERSTOOD (4.0 and 4.5 errors).

## Section 7: the grades (48 numbers, line 73.68)

| theory | footing | chi-square | rows, lowest to highest | rows under the line | word of this program |
|---|---|---|---|---|---|
| ordinary halos | both | 84.7 | 77.5 to 97.4 | 0 of 5 | MISSES THE LINE |
| law alone | canonical | 141.2 | 98.6 to 202.6 | 0 of 6 | MISSES THE LINE |
| law alone | alt | 160.1 | 111.0 to 250.7 | 0 of 6 | MISSES THE LINE |
| larger of law and halo | canonical | 197.6 | 152.2 to 303.3 | 0 of 6 | MISSES THE LINE |
| larger of law and halo | alt | 237.9 | 186.3 to 370.4 | 0 of 6 | MISSES THE LINE |
| form B | canonical | 69.1 | 57.4 to 93.1 | 3 of 6 | MEETS THE LINE |
| form B | alt | 71.1 | 59.6 to 100.6 | 4 of 6 | MEETS THE LINE |

Where they miss:
- Ordinary halos: too heavy inside 0.4 Mpc round the largest galaxies (3.1 errors), too light round bin 2.
- Law alone: too much beyond 1.1 Mpc in every bin (4 to 7 errors).
- Larger of the two: the same, and too heavy inside for the largest galaxies.
- Form B: a little too much beyond 1.1 Mpc in bins 2 and 4 (3.0 errors each).

By bin and by range: `env3_grade.out`.

## Trying to break form B's pass (after the grades, no words; `env3_after.out`)

- **Its own number.** A was set with ordinary halos as the lens. With form B as the lens, ALL galaxies ask for 0.576 (canonical) and 0.574 (alt), below the floor of 0.6. Section 5 would then say NOT GOOD ENOUGH. The outer range of section 6 would be off by 2.8 errors. (Its chi-square on the list would be 64.6 and 65.8.)
- **The blind program's number.** With A = 0.637 form B has 73.2 (canonical, under the line) and 75.8 (alt, over it).
- **The error of the made sky.** Without it in the errors: canonical 73.1 (under), alt 75.3 (over).
- **The satellites' cut.** Without it: 93.1 and 100.6.
- Ordinary halos stay above the line for every A tried (84.4 at best).

## Controls

1. Lone halo: 0.14 per cent on centre, 1.14 per cent off-centre (line 2). Pass, after a fault in the table was put right (D27 to D29).
2. Random points: -0.009 +- 0.028, +0.007 +- 0.022, +0.012 +- 0.021. Pass.
3. ENV2's version again: ratios 0.94 to 1.07 (joined over bins). Pass.
4. Known grades: 199.11 / 195.83 and 127.03 / 95.08. Pass.
5. MUTATE: section 5 fails, exit 1. Pass. (Beside the satellite share, which it breaks by its own making, it also asks for A = 1.56.)

## Biggest doubt

The surroundings. The made sky has 1.6 times too much matter around galaxies and we do not know why. One number for all distances and all galaxies is a patch. The two programs patch it nearly alike (0.611 and 0.637) and still disagree on what the list's rule does beyond 1.1 Mpc.

Also: the table fault was found after section 5 had been read once (A was 0.604, same word). And this program's writer saw the second program's headline numbers before running sections 6 and 7; both programs were already written and were committed unchanged before their first run (D31).

## Not done

- Why the two programs differ beyond 1.1 Mpc. This writer was not to read the second one.
- A second check of form B: the headlines of the second program name no grade for it.
- Why the made sky is too heavy around galaxies.
- The concentration rows leave the light hosts as they are (D27).
- G11a itself is not touched, and no gate word moves.
