# NCZ1 result: do the companions of big neighbours make the slow companions of gas-rich discs? NOT REPEATED. The first program says THEY DO NOT, the blind second one CANNOT TELL, on both footings

2026-12-25. TEST lane, idea 756 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 8). Rules, programs, simulation and power table committed before the reading (86e319f272). A second program was written blind to the first, with its own method, and sealed before it read (`second_program/`). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled; here they agree to the last digit shown unless two numbers are given.

## The question
[CGS1](../../closure_2026_12_24/CGS1_companions_by_gas_share/RESULT.md) found that small companions of gas-rich discs move slower at equal ordinary mass. Its weakest point: a big neighbour's own fast companions may have been counted as the host's, more often round gas-poor discs. Take them out. Does the trend go?

## The words
| | canonical | alt |
|---|---|---|
| First program | **THE NEIGHBOURS DO NOT MAKE IT**, FRAGILE (1 of 17 rows) | the same |
| Second program, blind | **CANNOT TELL**, FRAGILE (7 of 23 rows: five to DO NOT, two to MAKE IT) | the same |
| **Lane, by the rules page** | **NOT REPEATED** | **NOT REPEATED** |

| slope of companions' log speed on log gas over stars | first program | second program, main way | second program, its check |
|---|---|---|---|
| how neighbours are taken out | zones of 2 halo radii cut away | a part of their own in the fit, out to 4 halo radii | only companions twice as near to the host |
| all companions | -0.059 +- 0.016 | -0.051 +- 0.016 | -0.051 +- 0.016 |
| **neighbours' taken out** | **-0.054 +- 0.017** | **-0.034 +- 0.016** | **-0.048 +- 0.017** |
| the law on ordinary matter alone should read | +0.020 | +0.003 | +0.008 |
| law missed by | 3.4 errors | 1.8 | 2.6 |
| **step, as a share of the trend (0.075)** | **2 +- 11 per cent** | **21 +- 9 per cent** | -3 +- 16 per cent |

The rows of the first program run from -9 to +12 per cent, but for hosts lone only to 300 kpc: 36 +- 22, CANNOT TELL.

## What both programs agree on
- **The neighbours' own companions, taken narrowly, do not make most of the trend.** Within 2 halo radii they move the slope by 0.002 +- 0.008 (first) or 0.007 +- 0.005 (second, after its word).
- **They are about as common round gas-poor as round gas-rich hosts:** 3.9 / 3.4 / 4.0 per cent of all companions for gas-poor / middle / gas-rich (first), 3.8 / 3.0 / 3.3 (second). To fake the trend they would have to be some 9 per cent, nearly all round gas-poor hosts.
- **Even an impossible worst case is not enough.** If every companion in a zone of a gas-poor host were the neighbour's, and none round gas-rich ones, the slope would be 0.036 below the law's own. It is 0.075 below.
- **Neighbours with no listed star mass matter little:** 1 +- 14 per cent of the trend (first), +0.007 +- 0.005 in slope (second).
- **The side of the sky does not give them away.** Towards the neighbour less away from it: -0.031 +- 0.028 (first), +0.022 +- 0.03 (second). Neither is a finding, and they lean opposite ways.

## Why the programs differ
The second program's part looks out to 4 halo radii and takes 19 per cent of all companions, against the 4 per cent that counts allow. Its own attack says most of its step is not the neighbours' companions: placed only at 4 to 12 radii, where a neighbour has none, it moves the slope by nearly as much (+0.013 +- 0.006). **So it measured something wider: the crowd that shares a big neighbour's surroundings and speed.**

The first program tried this after both words (`ncz1_wide_*.out`, no vote): zones of 4 halo radii move the slope by +0.016 +- 0.016, against the turned zones by +0.015 +- 0.014. The same direction, too weak to confirm or refuse.

## The doubt that stays, in a new form
- **The trend is about three times steeper round hosts with a big galaxy 500 to 700 kpc away,** and stays so with the zones out: -0.139 +- 0.041 before, -0.125 +- 0.052 after. All other hosts: -0.043 +- 0.020 before and after.
- **[LPG1](../../closure_2026_12_24/LPG1_loneliest_discs_predicted_gas/RESULT.md)'s far steeper slope does not go away either.** Its hosts have a big galaxy 300 to 1,000 kpc away and gas told from light: -0.261 +- 0.034 before, -0.179 +- 0.048 outside the zones, -0.183 +- 0.044 outside the turned ones. By the rule fixed beforehand THE EXCESS STAYS (3.2 errors below halos by star mass). LPG1 and CAR1 had named the neighbour's own companions as its likely cause. **That is not borne out.**
- **The drift with loneliness shrinks, but the zones are not a clean proof of why.** Lone to 300 / 500 / 700 / 1,000 kpc: -0.095 / -0.059 / -0.043 / -0.041 before, -0.065 / -0.054 / -0.043 / -0.044 outside the zones. At 300 kpc the turned zones do the same (-0.060): what goes is hosts close to big galaxies, not the neighbour's side of the sky.
- **So the lean is on the hosts near big galaxies, or on their surroundings, not on whose companions are counted.** What it is stays open. One thought, not tested: gas-poor discs near a group may themselves be members or former members of it.
- **The loneliest hosts still show a trend, weakly:** no big neighbour within 1,000 kpc, zones out: -0.044 +- 0.024 (first), 2.3 errors from the law; -0.021 (second), which refuses nothing.

## What it means
- **CGS1's doubt 1, as it was worded, gets much weaker, but the lane does not close it.** The blind program could not say so by its rules.
- **CGS1 stands as it was: FRAGILE.** It should be quoted with this lane: neighbours' own companions do not explain it, hosts near big galaxies carry much of it.
- **No win for the law, none for ordinary halos.** With the second program's part in the fit both fit.
- Doubt 2 of CGS1 (star masses wrong in step with gas share) was not touched here.
- **What would settle it:** three to four times as many companions round hosts with nothing big within 1,000 kpc, from DESI's later releases. On these catalogues this question is done; no rerun.

## Mistakes and doubts
- **Not a new measurement.** Same hosts, same companions as CGS1. Only the question is new.
- **The turned zones are a weak control for hosts that lie inside a zone themselves:** both then take the host's surroundings away. The row that leaves those hosts out gives 1 +- 10 per cent.
- **The first program's outputs were first written into CGS1's folder** by a path mistake, before any reading. They were moved and remade; nothing of CGS1's was changed.
- The neighbour's halo comes from its star mass by one recipe. A group's halo is larger than its brightest galaxy suggests; the rows with zones of 2.5 radii and the second program's radii x 1.25 cover part of that.
- In Simba the zones catch 80 per cent of the neighbours' companions, not all, and Simba has fewer of them than the sky (1 per cent more in the zones than in the turned ones, against 4).
- The second program's own slips are in its [REPORT.md](second_program/REPORT.md). It kept its test scripts in its own scratch folder; it opened nothing of the first program.
- **The other half of row 8,** idea 776, was run the same day as [LOV1](../LOV1_do_faster_discs_have_faster_companions/RESULT.md): CANNOT TELL.

## Files
`ncz1_lib.py`, `ncz1_sim.py` (Simba: `ncz1_whose.out`, `ncz1_plant.out`, `ncz1_line.json`), `ncz1.py` (`ncz1_power.out`, `ncz1_checks.out`, `ncz1_word.out`, `ncz1_rows.out`, `rows/`), `ncz1_lpg.py` the second question; after the word: `ncz1_after.py` (sides, places), `ncz1_wide.py` (large zones), with their `.out`; `second_program/` the blind one with its seal.

NCZ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
