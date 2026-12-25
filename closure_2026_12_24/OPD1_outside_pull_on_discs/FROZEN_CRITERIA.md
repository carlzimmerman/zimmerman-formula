# OPD1: does an outside pull slow a galaxy's rotation?

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt never pooled. Written before the miss of any real disc was set against the pull computed here. Committed alone.

## Why
In MOND a galaxy that is pulled as a whole by its surroundings turns slower, even if the pull is the same all over it. In Newton's and Einstein's gravity it does not (strong equivalence principle). In form B as adopted there is no such effect either. Chae and others (2020, 2021) report it in 153 SPARC galaxies at 4 to 5 errors, with a fitted pull of 0.05 a0. Paranjape and Sheth (2022) dispute it. Our earlier tries on SPARC had no power (EFT1, EFT2). Here: 10,728 radio discs.

## The pull
Arrows of all 2M++ galaxies out to 125 Mpc/h added up, matter going with light at the map's published strength, plus the published pull from further out. Two versions:
- **full:** every neighbour, softened at 0.7 Mpc/h;
- **far:** softened at 4 Mpc/h. Near neighbours are blurred out; only the large mass around is left.

## The rules (no free number)
| | rule | pull put in |
|---|---|---|
| **M21** (main) | Chae 2020 eq. 6 (= 2021 eq. 2) | ordinary matter's Newtonian part of our pull (0.157 of it), turned into an actual pull by their e_N = e^2 / (1 + e) |
| A20 | the same rule | our actual pull as it is |
| N21 | the same rule | as M21 with 8 times less ordinary matter (their "no clustering") |
| F22 | Chae and Milgrom 2022, full solutions, AQUAL | NO POWER here: the effect is 0.0005 dex. Not graded |

**M21 is the claim:** for 102 of their own galaxies our recipe gives a middle pull of 0.055 a0. They fit 0.053 (`opd1_sparc.out`). Each rule is carried through a made-up disc (stars, hydrogen, curve, line, W20) into a change of the line width.

**Strength A:** 1 = the rule with our pull taken as exact, 0 = none. Our pull is not exact. On eight made-up skies where the true pull is known the claim would read (`opd1_mock.out`):
| crowding held | lowest | middle |
|---|---|---|
| M21, full | 0.56 | 0.63 |
| M21, far | 0.68 | 0.75 |
| A20, full | 0.46 | 0.54 |

## The fit
SUR1's joint robust fit: miss of log speed against the rule's column (effect at the disc's own pull less effect at the middle pull), each set's own terms and levels. **Crowding held beside it** (SND2's slope is known and is another matter). Also: alone; and the **fingerprint**, with the log of the pull held too, so that only the growth of the effect in discs of weak own pull is left.

**Error s = largest of four:** cubes of 40 Mpc; cubes of 80 Mpc; misses dealt out again; 60 maps turned about us. **Total e:** with what wrong distances fake added in quadrature (made-up skies: M21 0.05, A20 0.06, N21 0.10) and what supernovae still allow as a distance trend with crowding.

Reach, on misses dealt out again: M21 full +- 0.07, far +- 0.10, fingerprint +- 0.23; A20 +- 0.14.

## Words (main: M21, crowding held; each footing)
**1. The claim**
- **RULED OUT:** full at least 3 e below 0.56 AND far at least 3 e below 0.68.
- **THERE:** full and far at least 3 e above 0, fingerprint at least 2 e above 0.
- **CANNOT TELL:** anything else.

**2. Any outside pull**
- **NONE SEEN:** full, far and fingerprint all within 2 e of 0. The limit is then (A + 2 e) / middle of the claim, full and far.
- **SOMETHING FOLLOWS THE PULL:** full at least 3 e above 0. Then: LIKE AN OUTSIDE PULL if far is at least 2 e above 0; ONLY NEAR NEIGHBOURS if it is not.
- **CANNOT TELL:** anything else.

A20 gets word 1 with 0.46 and the full pull alone. **FRAGILE** if in a row marked * M21 lies less than 2 e below the claim, rows with e above 0.25 left out. **Joint:** a second program with its own map, pull and width model, whose writer sees no number of this reading, must give the same word. If not: CANNOT TELL.

## Ordinary halos (no word)
Speeds of simulated halos, picked like our discs, show A as well, because near big neighbours halos are trimmed. Crowding held: TNG300 full +0.52 to +0.71, lone +0.11 to +0.48; UniverseMachine full +0.09 to +0.40, lone -0.04 to +0.25. **Far: about 0 in both** (-0.40 to +0.25). So only the far pull tells an outside pull from ordinary halos. Paranjape and Sheth find the other sign in their made-up catalogue; we do not know why.

## Rows
old sets*; fresh sets*; nearer than 60 Mpc; beyond 60 Mpc*; lone discs*; densest tenth out*; strongest pulls out*; weak and strong own pull; speed through the cosmos held*; softened at 2; rule at half the hydrogen edge instead of the line; line shape and size out*; cz / 70; W50.

## Known before, said openly
- SND2: these discs turn slower in crowds. That alone makes A of about +0.3 when crowding is not held.
- KMP3W, after the fact, on a third of these discs and worse distances: log a0 falls by 0.030 +- 0.026 per tenfold pull with crowding held. That is A of about +0.2 +- 0.2.
- RFS1: speed through the cosmos does not matter (b = -0.003 +- 0.009). The far pull goes with that speed (r = 0.78), so the far reading can be guessed: about 0.1 +- 0.2.
- SUR1: neither do depth, local density or local expansion.

My guess, written first: the claim RULED OUT, full A about +0.1 and far A about 0, NONE SEEN.
