# NCZ1 frozen criteria: do the companions of big neighbours make the slow companions of gas-rich discs?

2026-12-25. TEST lane, idea 756 of [galaxy_spin_1000](../../galaxy_spin_1000/README.md) (its row 8; idea 776 of that row was run as [LOV1](../LOV1_do_faster_discs_have_faster_companions/RESULT.md)). Committed with the programs, the simulation and the power table before any slope with neighbours taken out was read. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle. No download.

## 1. Why
CGS1 found that small companions of gas-rich discs move slower at equal ordinary mass: slope -0.059 +- 0.017 of log speed on log gas over stars. The law on ordinary matter alone should read +0.016. Its weakest point (its doubt 1, LPG1, CAR1): the slope shrinks as the hosts get lonelier, and hosts with a big galaxy nearby show a far steeper one. **A big neighbour's own fast companions may have been counted as the host's, more often round gas-poor discs.** Nobody has tested that. This is not a new measurement of the slope. It asks whether one named cause makes it.

## 2. Known before (not blind)
CGS1, LPG1, CAR1 and LOV1 in full, with all their slopes. Counted for this page, over all hosts together: how many companions lie in the zones below. **Not looked at:** any slope, width or mean speed with zones taken out, and any count of zone companions by gas share.

## 3. The zones
- **Hosts, companions, fit:** CGS1's, unchanged (10,446 companions 30 to 300 kpc from 6,893 hosts, lone to 500 kpc).
- **Big neighbours:** every galaxy with star mass above the host's ordinary mass less 0.5 dex, as in CGS1's lone cut, out to 3.2 Mpc and 3,000 km/s. Half of the hosts have one within 1 Mpc, 94 per cent within 3.
- **Zone:** within 2 halo radii of the neighbour on the sky (halo by Moster's recipe from its star mass) and within 500 km/s, or 3 of its halo's speed spreads if that is more, of its speed. Companions in any zone are taken out.
- **Control:** the same zones turned through the host, place and speed both flipped. They take out companions at the same distances and speeds, but hold no neighbour.

**The zones do what they should in Simba** (`ncz1_whose.out`), where it is known whose companion is whose: they take 80 per cent of the neighbours' companions (91 for hosts lone to 300 kpc) and 12 per cent (25) of the host's own.

**On the real sky** they hold 2,288 of the 10,446 companions, the turned ones 1,891. So about 4 per cent of all companions look like the neighbours' own.

## 4. The numbers
- **Step** = slope outside the zones less slope of all, each less what the law should read there (`ncz1_line.json`, from seven models planted in Simba: read = 0.95 x true + 0.013 for all, + 0.016 outside the zones). It is told as a share of the 0.075 by which CGS1's slope lies below the law's.
- **z** = errors by which the slope outside the zones misses the law, the forecast's error included.
- Errors: hosts drawn again, and cubes of 40 Mpc drawn again, 150 times, all slopes from the same draw; the larger.

## 5. Words, one per footing
| word | when |
|---|---|
| THE NEIGHBOURS MAKE IT | step above 2.5 errors, and the law fits outside the zones (z within 2) |
| THE NEIGHBOURS DO NOT MAKE IT | step below half of the 0.075 by 2 errors, and the law is still missed by more than 2 errors |
| CANNOT TELL | else |

**FRAGILE** if a counted row changes the word. Seventeen rows: zones of 1.5 or 2.5 halo radii; narrow (300 km/s or 2 spreads) or wide (1,000 km/s) in speed; smaller neighbours too (to 1 dex below); only neighbours heavier than the host; galaxies with a redshift but no listed mass counted as 10^10.2 (314,000 of them); step taken against the turned zones; hosts that lie in a zone themselves out altogether; lone to 300 or 700 kpc; companions beyond 1.5 or 4 arcmin; window 700 km/s; one floor share per ring; one weight per host; FASHI alone.

**Shown, no vote:** lone to 1,000 kpc; only where the DESI group list is full; share of zone companions less turned ones by thirds of gas share; whether zone companions share the neighbour's speed; halos by star mass and the calm-charge form outside the zones.

**Second question, own word** (`ncz1_lpg.py`): LPG1's 11,919 hosts with a big galaxy 300 to 1,000 kpc away, gas told from light, gave -0.261 +- 0.039. THE EXCESS GOES AWAY if the slope outside the zones is within 2 errors of halos by star mass (-0.020 +- 0.012), STAYS if below them by more than 2.5, else CANNOT TELL.

## 6. Power on made-up speeds (`ncz1_power.out`)
Real places, 24 skies each, every sky set to the slope on record, real-size errors.

| made-up world | step | words |
|---|---|---|
| halos by star mass, no companions of neighbours | +0.001 | DO NOT 23, CANNOT TELL 1 |
| the law; 7.5 per cent are neighbours', somewhat more round gas-poor hosts | +0.027 | MAKE IT 14, CANNOT TELL 7, DO NOT 3 |
| the law; 9.4 per cent, much more round gas-poor hosts | +0.036 | MAKE IT 22, CANNOT TELL 2 |
| the law; every companion in a zone of a gas-poor host is the neighbour's, none round gas-rich ones (13.5 per cent) | +0.039 | MAKE IT 23, CANNOT TELL 1 |

**Known already from this table:** even the last, impossible world makes a slope of only -0.036 against the law's own. Neighbours with a listed mass can make about half of CGS1's slope at the very most. In that case the word MAKE IT means: enough that the law is no longer refused.

Checks passed (`ncz1_checks.out`): planted change of the real speeds comes back in all three slopes; shuffled gas shares give zero.

## 7. What each word would mean
- **MAKE IT:** CGS1's result is withdrawn as evidence against the law on ordinary matter alone. The gas puzzle then stands on the discs' own rotation only.
- **DO NOT:** CGS1's doubt 1, in the form of neighbours' companions, falls. Its second doubt (star masses wrong in step with gas share) and the drift with loneliness, if it stays, remain.
- No word is a win for the law or for ordinary halos.

A second program is written blind to the first, with a way of its own to take neighbours' companions out. If the words differ, the lane is NOT REPEATED.

NCZ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
