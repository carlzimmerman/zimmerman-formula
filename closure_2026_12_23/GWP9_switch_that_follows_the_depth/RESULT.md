# GWP9: can the switch hold large galaxies?

2026-12-23. Page: [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), then [AMENDMENT_A1.md](AMENDMENT_A1.md), each committed alone before its runs. What was changed on the way: [DEPARTURES.md](DEPARTURES.md). Blind second program: [GWP9B](../GWP9B_blind_carried_state/RESULT_BLIND.md). Cold dark energy, never a particle.

## Result

**Large galaxies no longer break. One switch speed for galaxies, groups and clusters together is still not found.**

GWP6's full equation lost galaxies of 1e11 Msun: 3 of 12 on the law (canonical), 4 of 12 (alt), 10 needed. With the state of each charge carried along and every change of state paid for, they hold in two programs, one of them blind: 11 or 12 of 12 on both footings, at both switch speeds. What stops a full pass is clusters at the first speed, and galaxies of 3e11 Msun and groups at the second.

| | this program, canonical | this program, alt | blind, canonical | blind, alt |
|---|---|---|---|---|
| **OWN, 473 / 571 km/s today** | | | | |
| 1e9, 1e10, 1e11 Msun on the law, of 12 | 11, 12, **11** | 12, 12, **11** | 12, 12, **12** | 12, 12, **12** |
| 3e11 Msun | 6 | 11 | 12 | 12 |
| clusters | CANNOT TELL | CANNOT TELL | FITS | CANNOT TELL |
| groups | miss | miss | miss | miss |
| word | CANNOT TELL, FRAGILE | CANNOT TELL, FRAGILE | FIXED, FRAGILE | CANNOT TELL |
| **NEAR, 386 / 404 km/s today** | | | | |
| 1e9, 1e10, 1e11 Msun on the law, of 12 | 12, 12, **12** | 12, 12, **11** | 12, 12, **12** | 12, 12, **12** |
| 3e11 Msun | 4 | 8 | 9 | 9 |
| clusters | FITS | FITS | FITS | FITS |
| groups | miss | agree, weakly | miss | miss |
| word | FIXED, FRAGILE | FIXED, FRAGILE | FIXED | FIXED |
| one setting for all | NOT ALL | NOT ALL | NOT ALL | NOT ALL |

"FIXED" is the page's word LARGE GALAXIES FIXED: 1e9, 1e10 and 1e11 Msun hold and clusters fit. Outputs: [OWN](gwp9s_grade_OWN.out), [NEAR](gwp9s_grade_NEAR.out).

## Why they broke

Calm matter takes part in the push and settles onto the law; stirred matter does not. In GWP6 the switch itself pushed on the motion. By hand, from the energy of the push: a charge cannot be let go before its own random energy equals the depth it leaves. A switch at a fixed speed therefore breaks wherever the push is deeper than 0.68 s_c^2 (power 8). Galaxies of 1e11 Msun stand at 2 to 5. Small galaxies are shallower.

## Two tries

1. **A switch that rises with the depth: out.** It is stable at every depth, but the push then depends on itself, the field has two answers, and jumping between them makes energy. It fails its own check of the books ([output](gwp9_check.out)). No galaxy was run.
2. **The state is carried.** Each charge has a state between calm and stirred. It moves toward what the switch asks for in the time to cross a tenth of its radius. Turning calm costs energy, taken from what neighbours have shed, then from the charge's own motion; if neither is there, it does not happen. Being stirred gives energy back. Energy is kept to 0.3 per cent or better in the five balls tried, one of them only with half the step (it missed by little with the whole one, S1); with the payment left out the check refuses the run ([check](gwp9s_check.out), [sabotage](gwp9s_MUTATE.out)).

## What breaks it

Rows at OWN, 1e11 Msun and clusters at history 0.4:

| row | canonical | alt |
|---|---|---|
| change of state ten times slower | **6 of 12**, clusters fit | **9 of 12**, clusters miss |
| another seed of the throws | 11 of 12, **clusters miss** | 12 of 12, clusters fit |
| nodes 8 per cent apart | 11 of 12, clusters fit | 12 of 12, **clusters miss** |
| own motion pays first | 12 of 12, clusters fit | 12 of 12, **clusters miss** |
| nodes and steps half as wide | 10 of 12, **clusters miss** | 12 of 12, **clusters miss** |
| ten times quicker (no vote) | 12 of 12, clusters fit | 12 of 12, clusters fit |

Rows at NEAR. Clusters fit in every row, on both footings:

| row | canonical | alt |
|---|---|---|
| change of state ten times slower | **6 of 12** | **9 of 12** |
| another seed of the throws | 12 of 12 | 11 of 12 |
| nodes 8 per cent apart | 10 of 12 | 11 of 12 |
| own motion pays first | 10 of 12 | 12 of 12 |
| nodes and steps half as wide | 11 of 12 | 12 of 12 |
| ten times quicker (no vote) | 10 of 12 | 12 of 12 |

The blind program ran no slow row at NEAR.

- **The time to change state is chosen by hand, and it matters.** Ten times slower, nearly all the misses here are too heavy at the edge, by 0.11 to 0.16 dex with 0.10 allowed. The blind program keeps 11 and 12 of 12 in the same row at OWN.
- **At OWN clusters depend on luck.** Their centers hang on a chain of throws. In the blind program five seeds of one alt cluster give C from +1.7 to +5.9 errors, as wide as the lines that grade it. One run a case is thin. At NEAR no row moves them.
- **3e11 Msun is not settled at OWN.** This program has 6 of 12 on canonical, the blind one 12. Here a dense lump forms in some galaxies and stays stirred, because it cannot pay for turning calm. Three such galaxies were rerun: with nodes and steps half as wide two of the three come back onto the law, with another seed none does. So part of the miss is this program's own graininess, and neither number should be quoted alone. At NEAR both programs fail 3e11.

## Limits

- **The rule for changing state is put in by hand.** GWP4 had the switch from an action; here no action gives it. That is a step back, and the price of holding the large galaxies. [RFM3](../RFM3_relativistic_form_with_a_carried_state/RESULT.md) adds that this rule keeps momentum only on average, which the relativistic form does not allow.
- **By hand besides:** that calm charge settles and how fast (2 Gyr), who is thrown and at what speed, the threshold 0.08, the power 8. NEAR was picked in GWP7 from earlier runs, not derived.
- **No win over ordinary halos.** They fit clusters with no switch at all. In the blind program groups come out too light even without a push, so its groups say little about the switch.
- Halos are round, one body at a time, with no mergers. The same twelve histories and the same clusters as GWP5 to GWP7: this is not fresh data.
- The blind writer knew their own earlier numbers and what the frozen pages quote, and no number of this lane.

## What would settle it

A reason for the rule that changes the state, from an action, that also keeps momentum. [GWP11](../GWP11_ceiling_on_the_push/RESULT.md) tried to do without a carried state, by a push with a ceiling: galaxies up to 1e11 Msun hold there too, but nearly all of 3e11 Msun fail and its word is CANNOT TELL. It also finds that groups stand no deeper than large galaxies, so no single depth can part the two.

GWP9; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled
