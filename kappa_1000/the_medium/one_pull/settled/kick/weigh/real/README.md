# The clock that weighs all matter, with galaxies of measured size (27 December 2026)

**By the lines fixed beforehand: STRAINED on alt, CANNOT TELL on canonical, where the two programs disagree on how late a small galaxy forms. FRAGILE on both. With real sizes nothing fails in both programs, and the light round lone galaxies fits well. The first try, with galaxies far too wide, [had failed](../README.md) on one pull, on nowhere both and on the light.**

**But the graded runs were a lucky draw. With other random spins for the cold dark energy about one galaxy in six loses its steady pull (19 of 112), and about one in eleven loses its stars (10 of 112), thrown out by the push of the switch. The word turns with the draw: one of three other draws would read FAILS AT ONE PULL on canonical. Without that push, or without the switch, 0 of 56 are lost.** The other draws came after the grading and have no vote.

So this version is neither ruled out nor shown to work. Its weak point is the push, not the switch. **[Mended the same day](../smooth/README.md), by lines fixed first: a switch that weighs a whole closed surface at once loses 0 of 84. Fragile, and not local.**

A second try after a failure. Rule, galaxies and lines first ([LINE_REAL.md](LINE_REAL.md), 5032acaa42), programs before any graded run (bc23aad4f4, 92b727ffec). Not reviewed by a second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## The graded row ([grade_real.out](grade_real.out))

Stars and cold gas as in 160 SPARC discs, thin hot gas around them ([galaxy.out](galaxy.out)). Seven masses, 1e10 to 10^11.5 Msun.

| canonical / alt | program one | program two | word |
|---|---|---|---|
| **H1, one pull** at 15, 30 and 100 kpc: galaxies lost | 0 / 0 of 7 | 0 / 1 of 7 (10^11.5 on alt: 14 per cent off at 100 kpc) | PASS / STRAINED |
| **H2, it forms:** late by, per cent (PASS to 10, STRAINED to 20) | 11 / 11 | **23** / 16 | **open** / STRAINED |
| **H3, nowhere both:** galaxies over the line | 0 / 0 of 7 | 0 / 0 of 7 | PASS |
| **L, light,** chi-square for 7 (fails from 21.8) | 4.4 / 5.0 | 6.5 / 3.2 | AGREES |
| **C, companions,** push as a speed, km/s (line 150) | 9 / 4 | 1 / 11 | PASS |
| **E, heavy ellipticals,** errors | 1.5 / 1.4 | 1.1 / 0.9 | PASS |
| **T,** measured groups and clusters | CURED | the same table | CURED |
| **Z1, Z2,** share of a cluster lit; hearts | 0.001; -0.003 dex | 0.001; -0.004 dex | SAFE, PASS |
| **Z3,** gas discs in clusters, errors | 1.6 / 1.6 | 2.2 / 2.2 | PASS / STRAINED |
| **P,** trough over the heat of the gas (line 0.3) | 0.17 / 0.18 | 0.17 / 0.17 | PASS |

- **The light** fits as well as an ordinary halo does (6.9 and 6.8). The law alone to 1 Mpc fails (37.7 and 37.9).
- **Lateness is mostly the old clock's.** Without this switch a galaxy of 1e10 Msun is already 10 to 11 per cent late. In program two the switch adds up to 13 more, and that number too changes with the draw (10 to 23).
- **E passes generously** as before: NGC 720 is pulled 2.9 times harder than predicted at 8 Re, NGC 4649 3.0 times (canonical, first reading).

**FRAGILE.** 12 of 18 rows change the word or the list of failures on canonical, 12 on alt. One pull fails in both programs with the step at 12.75 to 13.25, with the kick at 250 km/s, with twice the clock shells and with galaxies gathered near z = 4 (canonical), and with a reading half as wide and gathered near z = 4 (alt). The light fails only for galaxies gathered near z = 4, in program one. In clusters of 10^14.5 the gas discs fail in program two (3.0 and 3.1 errors).

## How often is a galaxy lost? ([rate.out](rate.out), after the grading, no vote)

"Lost" as in H1. "Stars lost": today less than 0.7 of the galaxy's stars and cold gas lie inside 30 kpc.

| both programs and footings | lose their one pull | lose their stars |
|---|---|---|
| no switch, or switch without its push | 0 of 56 | 0 of 56 |
| **graded settings, four draws** | **19 of 112 (17 +- 4 per cent)** | 10 of 112 |
| the same, three times the cold shells, three draws | 12 of 84 (14 +- 4 per cent) | 6 of 84 |
| the same, four times finer steps for matter | 2 of 28 | 1 of 28 |
| galaxies wider, smaller, hot gas nearer, farther | 12 of 112 | 8 of 112 |
| step, kick, twice the clock shells | 26 of 112 | 13 of 112 |
| reading twice as wide | 1 of 28 | 0 of 28 |
| reading half as wide | 32 of 56 | 22 of 56 |
| gathered near z = 4 / near z = 1 | 17 / 9 of 28 | 2 / 0 of 28 |

- **It is not the grain of my shells.** Three times as many change the rate little: 14 +- 4 per cent against 17 +- 4.
- **The programs do not agree on the rate:** 4 of 56 in program one, 15 of 56 in program two (4 and 8 of 42 with the finer grain). They agree that it is not zero and that the push does it.
- **The losses are short bursts.** Caught at one moment, the pull at 15 or 30 kpc is more than 0.26 dex off the law's in 6 of 224 looks. So a survey of speeds would hardly see it. It would see the galaxies without stars, if there were one in eleven.
- **The mechanism is the old one** ([separate.py](../separate.py)): matter nearly as dense as the mean inside is cheaper to pack than to spread, so it parts into layers, and the push sits in them. Real sizes make it rare, not impossible.

## What the lines did not ask

- **Stars.** One pull is reckoned with the matter that is there, so a galaxy that lost its stars can still pass. I saw this only during the runs. In the graded row all seven keep theirs, in both programs ([stars_stay.out](stars_stay.out)).
- **The heaviest:** at 10^11.75 and 1e12 Msun only 0.11 to 0.27 of the stars and cold gas stay inside 30 kpc, in both programs and on both footings; the pull at 100 kpc swings by up to twice the law's. With finer time steps it is 0.29 and 0.59 at 10^11.75 in program one, so the share itself is not firm. Discs that heavy are rare, but they exist.
- **The smallest,** under 1e10 Msun, where many real discs are: two of eight in program one are blown apart, on alt. Which of them are lost changes with the time step. Program two gives no answer for six of its eight, five of them also without the switch. Here nothing is settled.
- **Farther out than 100 kpc** ([reach.out](reach.out)): up to 10^10.75 Msun the one pull holds through nearly the whole zone. At 1e11 it breaks in some runs from 140 to 190 kpc on. From 10^11.25 on it holds to about 100 to 210 kpc of 395 to 530, and 5 to 38 per cent of all shells beyond 10 kpc are off.

## Known answers ([known_real.out](known_real.out), [webs.out](webs.out))

- **(a)** With the new galaxies off `weigh.c` gives its old 477 numbers back in three runs, digit for digit. **(b), (c)** Half and nine tenths of the named matter rest within 1 per cent of the measured radii in both programs (line 15). The innermost tenth sits at 1.8 kpc instead of 1.3 in the smallest: my softening of 1 kpc.
- Patches that never turn round stay dark: 0.0000.

## What it means

- **The first failure was mostly the wide galaxies.** 28 of 28 lost then, about one in six now.
- **The switch itself does no harm here.** Groups and clusters dark, discs inside clusters nearly right, light right, companions quiet: all of it holds without the push. But the push is not a choice. It is what the clock's energy gives when the switch reads all matter, and leaving it out breaks the balance of momentum.
- **What would mend it** is a rule whose price does not drop as matter gets denser, so that no layers form. Reading over a wider stretch helps in these runs (1 of 28 lost). That is a hint seen afterwards, not a result.
- No win for the law. Ordinary halos fit the same light. Kappa is not derived.

## What I had expected

The word: STRAINED 0.35, CANNOT TELL 0.2, FAILS 0.3, HOLDS 0.15: both words that came were on the list. FRAGILE 0.75: right. H1 PASS or STRAINED 0.6: right. H2 PASS or STRAINED 0.8: wrong for program two on canonical. Light AGREES 0.7: right.

## Slips and limits

- **Momentum shared** where shells meet was the kinder choice, made knowing that. The old way loses 5 of 14.
- Not blind. The amount of hot gas is not measured; a quarter to three and a half times as much inside the same radius (the rows with hot gas farther and nearer) loses galaxies about as often.
- Galaxies are round and have today's sizes from the start. No stars blow gas out.
- Program two stops for small galaxies as it did before; the light fills those masses from the next one up.
- The row "reading twice as wide" said 2 of 56 here for a few minutes; it is 1 of 28.
- My grader read its row names from the wrong line and would not load; mended before any graded run. Program two first crashed on a name used twice; nothing had been stored.

## Files

Program one `../weigh.c`, `runs_real.py` ([runs_real.out](runs_real.out)); program two `second_real.py` ([second_real.out](second_real.out)). Light: `light_real.py` ([canonical](light_real_canonical.out), [alt](light_real_alt.out)), `../second_light_weigh.py` ([second_light_real.out](second_light_real.out)). `../heavies.py` ([heavies_real.out](heavies_real.out)), `../clusters_weigh.py` ([clusters_real.out](clusters_real.out)). By hand: [by_hand_real.out](by_hand_real.out). Grades `grade_real.py`, counts `rate.py`, `stars_stay.py`, `reach.py`.
