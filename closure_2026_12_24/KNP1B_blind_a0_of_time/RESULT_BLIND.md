# KNP1B: may a0 have fallen with the expansion? Blind second program, big galaxies only

2026-12-24. Information only. Written without a look at the first program's code, outputs or page; no number of it was met. Not blind to what ADDENDUM_A and GWP14B print ([PLAN.md](PLAN.md)).

## Answer

| footing | word by ADDENDUM_A, on the rows run here | how firm |
|---|---|---|
| canonical | **a0 MAY FALL, BUT SLOWER THAN H** | p = 1 fails **by a hair, within the scatter between seeds**. In the set asked for, the control row fails too |
| alt | **a0 MAY FALL, BUT SLOWER THAN H** | p = 1 fails by 0.004 to 0.021 dex; p = 1/2 holds with 3 of 4, and one of the three is close to the line |

Both words are the same with GWP14B's vote settings (set A) and with the literal law, where two shells that both still spread may meet (set B). The small galaxies of 1e9 Msun were not run, so these are words for the big ones only.

## Set A, GWP14B's vote settings (the set asked for)

3e11 Msun, seed 1. Misses in dex, log10 of the pull over the law of today's a0. The line is 0.10 at every radius from 2 kpc to R/2 and at R; a row holds with 3 of 4. All galaxies that miss do so at R/2 or at R; inside R/2 all are within 0.011 for the control, p = 1 and p = 1/2.

| row | on the law | worst miss, histories 3, 6, 9, 10 | miss at R |
|---|---|---|---|
| **canonical** | | | |
| control, a0 fixed | 2 of 4 **fails** | -0.018, +0.093, -0.112, -0.106 | -0.016, +0.093, +0.074, +0.083 |
| 1: p = 1 | 2 of 4 **fails** | -0.021, +0.116, +0.106, +0.0996 | -0.019, +0.116, +0.106, +0.0996 |
| 2: a0 fixed, rate as 1/H | 1 of 4 **fails** | -0.043, -0.123, +0.143, +0.140 | -0.037, +0.106, +0.143, +0.140 |
| 3: p = 1/2 | 4 of 4 holds | -0.014, +0.083, +0.084, +0.082 | -0.014, +0.083, +0.084, +0.082 |
| p = 3/4 | 4 of 4 holds | -0.017, +0.096, +0.089, +0.083 | -0.016, +0.096, +0.089, +0.083 |
| **alt** | | | |
| control, a0 fixed | 4 of 4 holds | -0.022, +0.077, +0.095, +0.086 | -0.013, +0.077, +0.095, +0.086 |
| 1: p = 1 | 1 of 4 **fails** | -0.020, +0.104, +0.121, +0.113 | -0.020, +0.104, +0.121, +0.113 |
| 2: a0 fixed, rate as 1/H | 1 of 4 **fails** | -0.035, +0.164, +0.119, -0.115 | -0.035, +0.164, +0.119, +0.107 |
| 3: p = 1/2 | 3 of 4 holds | -0.014, +0.088, +0.113, +0.094 | -0.014, +0.088, +0.113, +0.094 |
| p = 3/4 | 1 of 4 **fails** | -0.018, +0.102, +0.122, +0.107 | -0.018, +0.102, +0.122, +0.107 |

## Set B, the literal law (planned before the runs)

| row | canonical | worst miss | alt | worst miss |
|---|---|---|---|---|
| control | 4 of 4 holds | -0.095 | 4 of 4 holds | +0.099 |
| 1: p = 1 | 1 of 4 **fails** | +0.118 | 1 of 4 **fails** | +0.118 |
| 2: rate as 1/H | 1 of 4 **fails** | +0.140 | 1 of 4 **fails** | +0.182 |
| 3: p = 1/2 | 4 of 4 holds | +0.096 | 3 of 4 holds | +0.121 |
| p = 3/4 | 3 of 4 holds | +0.108 | 1 of 4 **fails** | +0.114 |

Every number: [galaxies.out](galaxies.out).

**Seeds.** History 9 with a second seed moves the worst miss of a row by 0.003 to 0.010 dex and changes no galaxy from on to off the law. But that is as large as many of the margins above. Canonical, p = 1, history 9 goes from +0.106 to +0.1004: 0.0004 less and, with history 10 as it is, that row would hold.

## Known answers: all pass ([known.out](known.out))

- Switches off: GWP14B's stored runs come back digit for digit (history 3 before the vote; afterwards all 8 control runs of set A and all 8 of set B).
- The push against its formula solved apart, 4,000 fluxes and epochs for each p and footing: 2e-13 or better. The rate as 1/H: 4e-16.
- The sabotage (threshold not divided by e^p) is refused.

## What this says

- **What goes wrong with p = 1 is only the edge.** At R the pull is 0.10 to 0.12 dex too strong where the line is 0.10. That is at histories 6, 9 and 10; history 3 is on the law in every row. With a0 fixed the pull is already 0.07 to 0.10 too strong there. So p = 1 adds only 0.01 to 0.04 dex, and at R/2 it lies **nearer** to the law than a0 fixed does.
- **The rate of meetings does more harm than a0.** With a0 fixed and the rate falling as 1/H the worst miss is larger than with p = 1 in 12 of 16 galaxies, up to 0.18 dex. A failure of both changes together must not be laid on a0 alone.
- By the addendum's rule, alt's reading of kappa (a0 from the critical density at every time) is closed inside this theory, since row 1 fails on alt in both sets. **That closing rests on 0.004 to 0.021 dex at one radius.** "Fails by a hair" is the fair way to say it.

## What it does not say

- Nothing about the real a0 of the past: no data were used. Nothing about where kappa comes from.
- That p = 1/2 is preferred. It passes a line; on canonical p = 0, 1/2 and 3/4 cannot be told apart.
- In set A canonical, p = 1 and the control have the same count, 2 of 4. There the failure of p = 1 is no evidence against a moving a0; only set B, whose control holds, can be read that way.

## Limits

One mass, four histories out of twelve, round bodies, one program that shares its base with GWP14B. K, q and w_b were chosen in GWP14 with a0 fixed and were not set anew for p > 0, which favours p = 0. The threshold flux rises as H in all rows, as the addendum asks. No finer steps or more shells were run here; GWP14B found up to 0.015 dex at R between step sizes, as large as the margins above.

**Changed after the plan:** nothing in the programs; their checksums are those of the commit before the runs.

KNP1B; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
