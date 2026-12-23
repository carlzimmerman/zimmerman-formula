# TCL2, review 1 (independent, hostile)

2026-12-23. Read: page, criteria, departures, programs, outputs, blind page and program, TCL1 with its review. Own program and count: `review/rev.c`, `review/rev.py`, `review/rev_*.out`. Canonical and alt never pooled.

## Verdict: STANDS WITH CORRECTIONS

The word SHUT FOR EVERY LOSS TIME, FRAGILE holds on both footings. No round growing cluster I tried under the page's clock loses it. But "on the law or below it" holds for the page's three histories only. A cluster whose supply pauses, without a loss, breathes, and its core then stands at up to 1.7 times the law. The page also does not say that two of its yardsticks could never be met.

## 1. Numbers and words

- The numbers I checked on the page match `tcl2_grade.out`, `tcl2_check.out` and the blind page. I counted C again from the stored runs with my own formula and TCL1's cluster values: all ten C agree to 0.01, the three controls also.
- The grading rule, the control rule and FRAGILE are applied as frozen. The milder word is taken as frozen.
- Not as frozen and not in `DEPARTURES.md`: the sabotage uses a limit of 1e9, not 10 (the blind program used 10, same word); k_run at all radii is printed for one case per loss time, not "for every case".

## 2. Physics of tcl2.c

No bug found. Gravity of all matter, turning term and Lambda have the right sign. The mean density is taken off the charge only, not twice. The push comes from cold matter and acts on cold matter. K and K_law are read at the same radius from the same run. The turn at 10 kpc keeps mass and energy. D0 follows H and stands above 1 before about redshift 7; there the push is a wall, as in HEQ4. The loss takes energy out and does not give it back, as HEQ5's rule says. That drives halos to rest, and rest means the law. So "on the law" with a loss is nearly built in once the halo has time.

## 3. Own program (another step scheme, own start, own units)

k_run at 100 kpc, X-COP like / CLASH like:

| case | canonical, page | mine | alt, page | mine |
|---|---|---|---|---|
| tau 1, j 0.2, e 0.4 | +0.01 / +0.01 | +0.01 / +0.01 | +0.01 / +0.01 | +0.01 / +0.01 |
| tau 4, j 0.35, e 0.6 | -0.00 / -0.01 | +0.06 / -0.02 | +0.12 / -0.01 | +0.16 / -0.02 |
| none, j 0.05, e 0.6 | -0.06 / -0.03 | -0.09 / -0.02 | -0.09 / -0.03 | -0.10 / -0.06 |
| none, j 0.2, e 0.4 | -0.49 / -0.68 | -0.42 / -0.66 | -0.52 / -1.05 | -0.65 / -1.19 |
| no push, j 0.35, e 0.4 | 1.67 / 1.80 | 1.68 / 1.79 | 1.55 / 1.67 | 1.57 / 1.66 |

## 4. Attack

**What the yardstick can show.** At 100 kpc the ceiling K = 1 is only 2.5 (X-COP) and 2.0 (CLASH) times the law on canonical, 2.7 and 2.1 on alt. The real mean less two errors is K = 1.03 and 1.96 on canonical, 0.85 and 1.62 on alt. So on canonical, and for CLASH on alt, no state of this clock can come within two errors. A halo exactly at the ceiling gives C 4.82 and 3.73. So WINDOW was out of reach before the first run. The open question was SHUT or CANNOT TELL. SHUT is lost at 2.0 (canonical) or 1.8 (alt) times the law, as a mean over 2 Gyr. That is the line the runs must be held against.

**What I tried (round; the page's clock unless said):**

| try | k_run or word |
|---|---|
| 20 to 70 per cent of the cluster early, then a pause, the rest at one go; 30 shapes, j 0.05 and 0.35, no loss | best X-COP +0.54 canonical, +0.41 alt (+0.43 and +0.50 with finer steps); CLASH +0.17 and +0.24. Smallest C 7.35 / 6.87: SHUT in all |
| of these, those whose late part has clearly come in (strength 2.1), no loss | -0.09 at best for X-COP like, +0.04 for CLASH like: SHUT |
| the 30 shapes, tau 4 | best X-COP +0.18 / +0.16; smallest C 9.17 / 8.20: SHUT |
| everything in one collapse (e 0.05) | at the law or below it in the mean; short peaks to 2.6 times: SHUT |
| core built before redshift 7, start at 100 | on or below the law: SHUT |
| start at redshift 100 | no change |
| D0 fixed, or as (1 + z)^0.8, or as H squared | on or below the law: SHUT |
| D0 = 0.5 at all times | up to +0.25: SHUT (C 8.87 / 7.87) |
| **D0 = 1 at all times** | +0.85 / +0.58, C 5.31 canonical; +0.92 / +0.70, C 4.06 alt: CANNOT TELL |
| **D0 = 2 at all times** | +1.46 / +1.35, C 1.35; +1.45 / +1.41, C 0.52: WINDOW |
| push that starts 0.05 to 3 Gyr before we look | core blown out: at the end 0.02 to 0.15 times the law |

- **The largest gap in the page.** Without a loss some of these cores stood at 1.5 to 1.7 times the law over 2 Gyr. At single moments they reached 2.3 times. For X-COP like clusters on alt that is 2.35, just over the 2.27 of "mean less two errors", for a moment. **It is the pause that does this, not the late matter.** The best cases have only 20 to 30 per cent of the gas in the body, and taking the late matter away altogether leaves k the same (`rev_gap.out`). Once the late matter really arrives the lift is gone. A core that is left alone breathes and is not slowed. So a faster late infall does not help: this supports the page's reason. The collapse at one go (e 0.05) gives peaks of 2.4 to 2.6 times in CLASH like clusters, but its mean stands below the law.
- **What does bring the core near the real clusters:** a limit of 1 to 2 in clusters, against the 0.074 that discs allow. That is an ordinary halo with a cap. It needs a limit that knows it is in a cluster; nothing in the rule gives that. A late start of the push is no way out: the two-Gyr mean can look right (C 0.0 for a start 0.2 Gyr ago), but the core is already gone when we look.

## 5. Faults, with the wording I want

**SERIOUS**

1. **Title and third bullet claim too much.** Title: "TCL2 result: a growing round cluster does not escape. In the histories run here the threshold clock's halo settles on form B's law or below it: SHUT FOR EVERY LOSS TIME on both footings, FRAGILE at 50 kpc". Add after the third bullet: "The review tried other histories. A fast late infall did not lift the core. A cluster whose supply pauses breathes, and without a loss its core then stands at up to 1.7 times the law over 2 Gyr; in single moments up to 2.6 times was seen. The word stays SHUT (smallest C 7.35 canonical, 6.87 alt)."
2. **The yardstick was partly out of reach.** Replace the last sentence of the third bullet: "In no voting run and at no moment of the last 2 Gyr did the core pass 1.14 (canonical) or 1.43 (alt) times the law. SHUT would be lost at 2.0 and 1.8 times. The real clusters' mean less two errors lies above this clock's ceiling on canonical, and for CLASH on alt, so no run could have reached it. For the same reason WINDOW was out of reach: at the ceiling itself C is 4.8 and 3.7."
3. **"So for round clusters the last way out is closed."** Write: "So for the round clusters tried, the last way out is closed."

**MINOR**

4. "Ordinary halos have no trouble here." Two of three sideways motions miss, by 3 and 5 errors. Write: "Ordinary halos can do it, at one of the three sideways motions tried; at the other two they are too heavy by 3 and 5 errors. They still do better than this clock."
5. "Move the result by 0.05 at most" hides a noisy case. Add: "At 4 Gyr on alt the kindest X-COP like run moves from 0.12 to 0.25 with twice the shells and to 0.31 with the smaller extra term (C 8.0 and 7.8)."
6. "Within 1 to 2 per cent in most runs". Write: "within 2 per cent in 107 of 108 runs at 0.5 to 2 Gyr, and in 21 of 36 at 4 Gyr".
7. "Without one it stands below the law". Add: "at 100 kpc; at 500 kpc single runs stand at up to 1.6 (canonical) and 1.8 (alt) times the law".
8. "No tau between 0.5 and 4 Gyr gives round clusters their cores": add "in the histories tried".
9. "Real clusters hold five times more": write "about five times as much (4.2 by gas pressure, 6.4 by bent light on canonical)".
10. Add to `DEPARTURES.md`: the sabotage limit 1e9 for 10, and the k_run table by radius printed for one case only.
11. Add to "Against this result": "A loss of energy leads to rest, and rest means the law. So the rows with a loss test only whether there is time to settle."

Round clusters only is said plainly enough. That ordinary halos do better is said, but only under "Control"; put one sentence of it into "In plain words".

Termination line: TCL2 review 1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
