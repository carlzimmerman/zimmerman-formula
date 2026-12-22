# WFI5 frozen criteria: why do lone red galaxies have fewer companions than simulated ones?

2026-12-22. Committed alone, before any number below marked "not known". Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. "Cold" means cold dark energy, never a particle.

## Question

WFI2 found that isolated red galaxies (log star mass 10.6 to 11.7, DESI DR1 groups) have fewer companions than red galaxies of the same star mass in UniverseMachine, most of all close in and round the heaviest. Which cause, and how much of it?

## Known before this file (not blind)

- WFI2 `wfi2_red_share.out` (area 3833, too large): red hosts, ln sky / UniverseMachine by ring; -0.25 to -0.58 at 30 to 60 kpc, +0.17 to -0.37 at 250 to 500.
- WFI2 A8, all hosts, 30 to 500 kpc: ln company sky less simulation -0.10 -0.06 -0.40 -0.07 -0.13 -0.51 -0.11 -0.23 -0.52. Its second program, all hosts, sky over simulation by ring: 0.62, 0.76, 0.65, 0.69, 0.70, 0.47, 0.65, 0.59, 0.47 at 30 to 60 kpc; up to 1.5 at 250 to 500 round light hosts. So cause (c) below is half answered already. With distance scale, host weights and 0.2 dex of extra star-mass scatter the heavy classes read 0.91, 0.83, 0.82.
- A first count with all targets (WFI2, too noisy in light classes) gave 0.1 to 0.35 more than the weighted count, of which 0.22 is only the 0.804 that WFI2's weights leave in.
- Simba over UniverseMachine for red hosts at area 3833: -0.3 to -0.8 at 30 to 60 kpc.

**Not known:** the all-target count done as below; whether independent images (KiDS) hold companions that DESI's target list lacks; the brightness of the same companions in both; the share of the simulation's companions that are orphans, by ring; anything at the right area for Simba; how noisy DESI star masses are; what any of these ways of losing companions does to speeds except random and most-stripped-first (1.00 and 1.05 to 1.08, WFI2 second program).

## Data

Repaired DESI group catalogue (masses and labels on one scale, lane MSS1); UniverseMachine DR1 at z = 0.19; Simba m100n1024 at z = 0.19; KiDS DR4 bright sample (r below 20, photometric redshifts) where it overlaps DESI; Wisconsin star masses as matched by lane MSS1. Nothing is downloaded.

## Measure

Classes: star mass 10.6 to 10.9, 10.9 to 11.2, 11.2 to 11.7; samples near (0.02 to 0.09, companions above 9.5), far (0.09 to 0.15, 10.0), deep (0.15 to 0.20, 10.3). Host isolated: no measured galaxy above its star mass less 0.15 dex within 1 Mpc and 1500 km/s, no brighter unmeasured target within 300 kpc. Companions: within 1500 km/s, rings 30, 60, 100, 150, 250, 500 kpc, ring 700 to 1000 taken off by area.

Reference: pairs weighted by 1 / (share of targets with a redshift at that separation, crowding and brightness), hosts by 1 / (their own share). Simulated star masses matched by number at 2720 square degrees, everything in one distance scale (H0 70, matter 0.3), simulated galaxies loaded low enough that no floor is touched, 19.6 per cent of them marked "no redshift" for the isolation rule only. Red in the simulation: lowest observed star formation, same red share as the sky in each star-mass bin.

D = ln (companions on the sky / companions the simulation gives for the same mix of hosts), summed over classes.

| zone | rings | classes |
|---|---|---|
| **IN** (main) | 30 to 100 kpc | all nine |
| **HEAVY** | 30 to 500 kpc | above 11.2 |
| OUT (excess, no word) | 250 to 500 kpc | 10.6 to 10.9 |

If D of red hosts in a zone is less than 3 errors below 0 or above -0.10, there is nothing to explain there and no words are given for it.

## Causes and how each is weighed

S = the change of D when the cause is put right; share = S / (-D of red hosts). Error e from redraws of hosts (sky 200, simulation 50).

- **(a) the survey misses them.** a1: for every target j near a host, measured or not, add 1 - (measured) / P, P the share used in the reference. If the weights are right this is 0 at every separation, for companions and for chance neighbours alike. Take off its density in the ring 700 to 1000 kpc; what is left are companions the weights do not put back. No redshift of the companion is used. A plain count of all targets less background is given beside it. a2: galaxies in the KiDS bright sample (r below 19.3, photometric redshift within 0.06 of the host's) that are missing from DESI's target list, by ring, less the same share at 700 to 1000 kpc; and DESI targets missing from KiDS, so that those missing from both can be estimated (as if the two losses were independent). S = a1 + a2.
- **(b) the simulation makes too many.** b1: UniverseMachine without its orphans (companions it goes on following by formula after the halo finder lost them, flag 8). b2: Simba instead of UniverseMachine. Both are upper limits: some orphans are real, and Simba's box is small (147 Mpc), its star particles coarse, and its galaxy finder merges close neighbours.
- **(c) wrong simulated galaxies are red.** share = 1 - D(all hosts) / D(red hosts). Colour does not enter D(all).
- **(d) companions' star masses are low near bright hosts.** The same companions' brightness in DESI's images less KiDS's, by ring, less the value at 700 to 1000 kpc, times 0.4, times the slope of the companions' numbers with star mass at the cut. A light loss common to both images is not seen.
- **(f) (added) hosts' star masses are noisier on the sky**, so "heavy" hosts are partly lighter ones. Noise of DESI's masses from three sets of masses for the same galaxies (DESI, Wisconsin, KiDS), less what the simulation already carries; the simulation is scattered by the difference and matched by number again.
- **(e) truly swallowed or stripped.** Left over: R = 1 - (a + c + d + f). It cannot be told from (b) by counting, so e lies between R - b and R, b the larger of b1 and b2.

## Words, per cause, main word from IN, HEAVY beside it where it differs

| word | when |
|---|---|
| EXPLAINS IT | share at least 0.75 and share - 2e above 0.5 |
| EXPLAINS PART | share at least 0.15 and above 2e, not the word above |
| DOES NOT | share + 2e below 0.25, not the words above |
| CANNOT TELL | anything else |

For (b) the word is given only if b1 and b2 give the same one, else CANNOT TELL. For (e): EXPLAINS IT if R - b passes that line, EXPLAINS PART if R - b passes the second line, DOES NOT if R + 2e is below 0.25, else CANNOT TELL.

**Rows** (a word that changes in one is FRAGILE): area 2600; area 3000; hosts not weighted; DESI redshifts only (flag 0); rings from 60 kpc (blending); isolation without margin (0 instead of 0.15); red in the simulation by light halo at equal star mass (link 0.45). Without any isolation: given, no word.

## Checks, before the real read

1. Known numbers: with WFI2's own settings the program gives back A8's nine ln company values, each within 0.05.
2. Known answer for a1: real measured galaxies only, a random part marked "no redshift" by the real share at their crowding and brightness, P learned again: S must be 0 within 2 errors; with 15 per cent more companions lost inside 100 kpc, planted, S must return that within 2 errors.
3. Destroyed: hosts' redshifts swapped among hosts of the same class: companions within 1500 km/s must vanish (below 5 per cent of the real count).
4. a2 with KiDS positions moved by 5 arcmin must find nothing.

A failed check: that cause is NOT EVALUABLE unless repaired in a dated amendment before its number is read.

## What companions lost that way do to speeds at equal star mass

Simulated companions are taken away until each ring has the sky's share (where that is below 1), in these ways: at random; orphans first; most stripped first; deepest in three dimensions first; lightest first. Pull from the speeds (30 to 300 kpc, one bell curve and a flat floor, factor = speed ratio squared, mean of the nine classes) against the untouched simulation. A way MOVES THE SPEEDS if the factor is off 1 by more than 0.03 and 3 errors. The ways that belong to causes with a share above 0.15 are named, and WFI2's 1.02 / 1.06 is restated with that range.

## What it cannot say

Whether a companion was swallowed or never fell in; anything about the law, which makes no prediction for places; anything about companions fainter than the cuts. One survey, looked at before. If red hosts lack companions for any of the causes a, d, e or f, "at equal company red galaxies look too strong" is not extra pull; if the cause is (c), it is the comparison; if it is (b), it is the yardstick. In every case WFI2's advice (compare at equal star mass) stays.

Termination line: WFI5; information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
