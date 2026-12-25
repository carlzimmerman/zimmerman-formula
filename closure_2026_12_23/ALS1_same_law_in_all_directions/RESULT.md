# ALS1 RESULT: the law's scale is not larger on one side of the sky. Two published claims are ruled out

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Rules: `FROZEN_CRITERIA.md`, committed alone first; programs, reach and the writer's page committed before the reading; second program by a writer who saw no number of this one and used another map of their own.

## Words (canonical and alt alike)
| | claim | first program | second program, own map | joint word |
|---|---|---|---|---|
| Zhou and others 2017, halves of the sky | 0.37 +- 0.04 | -0.026 +- 0.016, 7.7 errors below | -0.027 +- 0.017, 7.7 | **RULED OUT** |
| Chang and others 2018, dipole | 0.25 +- 0.04 | -0.028 +- 0.014, 5.5 errors below | -0.027 +- 0.016, 5.4 | **RULED OUT** |
| any direction at all, below 10 per cent? | | size 0.025, chance 0.88; largest allowed 0.102 | size 0.023, chance 0.92; largest allowed 0.108 | **CANNOT TELL**, by a hair |

D = change of a0 from the middle of the sky to the claimed direction, as a share. "Errors below" counts the claim's own error and 0.028 for streams the map may not know. 10,728 radio discs. Both claims stay ruled out in every one of 16 rows on both footings, in both programs. Not FRAGILE.

## In plain words
- Two papers, both on the same 147 galaxies, said a0 is a quarter to a third larger towards one side of the sky. Seventy times as many discs show nothing there.
- **No sign of any other direction either.** What we found is as small as chance makes it. The frozen line for "the same below 10 per cent" was missed by 0.002 (first) and 0.008 (second), so that word is not given.
- **A third paper** (Li and others 2021, the same 147 galaxies, D = 0.22 to 0.32 for five interpolation rules) is 4 to 8 errors above our number too (`als1_after.out`, after the fact).

## Why the claims may have come up (after the fact, a hint)
- As we read those two papers, their made-up skies scatter each point by its own error and leave out the scatter from galaxy to galaxy. That makes chance look too small.
- 147 of our own discs with every real link destroyed show a dipole of 0.25 or more, once the best direction is picked, in about half the tries (the second writer finds the same). SPARC's speeds are better than ours, so this is a hint only. CFG182 dealt SPARC's own galaxies out again and got a middle value of 0.34.

## What it means
- **For the law: a second test passed today.** One scale, the same whichever way we look and, by RFS1, however fast the galaxy moves.
- **Not a win over ordinary halos,** which expect the same.
- It takes away a published reason to doubt that a0 is one number. It does not say where a0 comes from.

## Rows (canonical; D along Zhou / Chang)
old sets -0.017 / -0.018; fresh sets -0.035 / -0.038; nearer than 60 Mpc -0.022 / -0.018; beyond -0.031 / -0.035; unknown outside flow left free -0.056 / -0.066; crowding not held -0.028 / -0.030; line shape and size out -0.029 / -0.032; 40 degrees off the Milky Way's plane -0.023 / -0.026; speed held -0.033 / -0.034; plain cz / 70 +0.027 / +0.028; each set out -0.017 to -0.033. Old and fresh discs point 121 degrees apart: no common direction.

## What could still hide a claim
- To hide 0.25 along the claim: star masses 0.14 dex too high there and too low on the other side, or distances 12 per cent too long, or widths 7 per cent too narrow (second writer). Nothing like that is known.
- An unknown flow of 50 km/s makes 2 to 3 per cent. So a dipole of a few per cent cannot be seen or excluded with these discs.
- Radio discs give one speed for each galaxy, not a full curve.

## Checked again, 24 December
- **Changes planted in the raw line widths,** before any step (`audit_size.py`): the program gives back 94 per cent, because far misses were pulled in before the fit. One joint robust fit gives back 99 and moves nothing. With 6 per cent counted, D along Zhou is -0.028 and along Chang -0.030; still 7.7 and 5.5 errors below the claims. The words stand. SND2's crowding slope was read the same way: its true size is about 6 per cent larger, its errors too.
- **From scratch,** no code shared (`audit_scratch.py`): D = -0.003 +- 0.033 along Zhou, -0.005 +- 0.029 along Chang. Same answer.
- `audit_plant.py` was the first try and planted too little: it forgot the programs' own rule from width to speed (log speed = 0.93 x log width), so its shares (0.84 to 0.89) are too low. Kept as it was; `audit_size.py` is the right one.
- Frames and signs by hand: the galactic centre and our own motion land where they should.

## Slips
None in the reading. The run took a little over two minutes, longer than planned.

Guess written first: both RULED OUT; free direction CANNOT TELL or SAME. Right.

Sources read for the claims: arXiv 1707.00417, arXiv 1803.08344, Chinese Physics C 45, 025107.
