# DSC2 RESULT: 3,638 discs by line width do not choose between the law and ordinary halos. Line and spread together favour the law over four halo recipes, but a complete simulated sky (Simba) does as well as the law

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Rules: FROZEN_CRITERIA.md (committed before any forecast was compared with a width).

## Words

| | canonical | alt |
|---|---|---|
| **lane word** | **CANNOT TELL, FRAGILE** | **CANNOT TELL, FRAGILE** |
| the law alone | FITS (chi^2 19.1, limit 23.0) | DOES NOT FIT (25.5, limit 23.0) |
| law ahead of: count / moster / behroozi / lensing | -1.6 / +20.8 / -3.4 / +2.1 | -8.0 / +14.4 / -9.8 / -4.3 |
| second program, blind | CANNOT TELL, FRAGILE | CANNOT TELL, FRAGILE |

Positive favours the law. Only the halos after Moster lose clearly.

## What it means

1. **Thousands of discs do not repeat the law's lead of DSC1.** Three of four ordinary halo recipes do as well as the law.
2. **It leans away from the law, not towards it.** Were the law exactly true, its lead over those three should have been +7 to +64 with these galaxies; it is -3 to +2 (canonical). Were those halos exactly true, it should have been -12 to -90. The data lie between: neither, as written, is the whole story.
3. **Where a variant moves the word, it moves to BENDS, HALOS LEAD:** canonical v5 (ring at 0.7 of the radius) and v8 (above 10^9.5 only); alt v4, v5, v7, v8, v9, v13. None moves it to the law.
4. **The discs turn 8 per cent slower than the law's canonical forecast**, over nearly the whole range (APF1's fresh galaxies: 6.5 per cent). The shared errors of star mass, gas, distance and width rule can absorb it, each by one to two of its errors. With a0 free the best value is 5.6e-11 instead of 9.36e-11 (chi^2 11.7 against 19.1).

## Why more galaxies will not help

The word hangs on one number nobody knows well enough: how wrong a single galaxy's star mass is. The rules take 0.12 dex.

| error of star masses (dex) | law ahead of count / moster / behroozi / lensing, canonical | alt |
|---|---|---|
| 0.06 | +6 / +45 / +14 / +20 | 0 / +38 / +7 / +14 |
| 0.08 | +4 / +38 / +9 / +16 | -3 / +32 / +2 / +9 |
| 0.10 | +1 / +30 / +3 / +9 | -5 / +24 / -4 / +3 |
| 0.12 (frozen) | -2 / +21 / -3 / +2 | -8 / +14 / -10 / -4 |
| 0.14 | -5 / +10 / -10 / -6 | -11 / +4 / -16 / -12 |
| 0.16 | -9 / -1 / -18 / -14 | -15 / -7 / -24 / -20 |

On a steep relation such errors flatten or bend the measured line. The same discs speak for the law or for halos, depending on it. Chance is no longer the limit: the steps' errors are already 0.008 to 0.011 dex, nearly all of it the floor for what is not modelled.

Also after the fact: read the other way (log of the mean halo mass), the halos after Behroozi fall behind (+13.6 / +7.2), count and lensing stay level. Another floor (0.004 or 0.015) changes no comparison with count, behroozi and lensing by more than 4.

## Addendum A1: line and spread together (rules in ADDENDUM_A1.md, frozen after the run above and before its own)

The spread of the discs about the line limits the star-mass error, and halos add spread of their own.

| | canonical | alt |
|---|---|---|
| **word** | **SPREAD AND LINE FAVOUR THE LAW, FRAGILE** | **the same, FRAGILE** |
| law ahead of count / moster / behroozi / lensing | +56 / +125 / +242 / +99 | +49 / +118 / +235 / +92 |
| the word becomes STILL CANNOT TELL with | w1 (halo scatter halved) | w1, w7 (ring at 0.7) |
| second program, blind | FAVOUR THE LAW, FRAGILE | FAVOUR THE LAW, FRAGILE |

| log ordinary mass | 9.6 | 10.1 | 10.6 | 10.9 | 11.1 | 11.3 |
|---|---|---|---|---|---|---|
| measured spread, dex in speed | 0.077 | 0.050 | 0.040 | 0.047 | 0.048 | 0.040 |
| smallest the law allows | 0.025 | 0.022 | 0.019 | 0.019 | 0.018 | 0.019 |
| smallest with count halos | 0.044 | 0.043 | 0.049 | 0.061 | 0.071 | 0.069 |
| smallest with lensing halos | 0.041 | 0.041 | 0.048 | 0.061 | 0.076 | 0.073 |

Halo recipes spread the giants more than nature does, even with star masses good to 0.04 dex, the smallest error allowed here. The same is in the literature: Desmond (2017) finds the spread predicted for SPARC 3.6 sigma too large. Simulated discs spread by about 0.07 dex in speed (EAGLE: Ferrero et al. 2017; Simba: Glowacki et al. 2020), with other definitions of speed and no measuring errors.

**What halos would need** (`dsc2_alike_*.out`, after the fact). Let halo mass be any power law of ORDINARY mass, two free numbers:

| halo-to-halo scatter, times the recipe's (0.20 dex at 10^10.5, 0.34 at 10^11 in halo mass) | 0 | 0.25 | 0.5 | 0.75 | 1 |
|---|---|---|---|---|---|
| misfit of free halos (law: 12.6 canonical, 18.9 alt, nothing free) | 10.3 | 10.3 | 10.5 | 18.4 | 58.4 |

So ordinary halos do as well as the law on two conditions: their masses follow the ordinary mass along a straight line, and discs of one mass live in halos about twice as alike as the recipes say.

**The second condition is met in a full simulation** (`dsc2_sims.out`, after the fact). Simba, central galaxies, scatter of log halo mass at given ordinary mass:

| ordinary mass (recipe: star mass) | 9.5-10 | 10-10.5 | 10.5-11 | 11-11.5 |
|---|---|---|---|---|
| recipe (Moster), at given star mass | 0.08 | 0.13 | 0.28 | 0.37 |
| Simba, as rich in hydrogen as these discs | 0.11 | 0.13 | 0.15 | 0.27 |
| Simba, the same and turning | 0.08 | 0.09 | 0.09 | 0.14 |

Its discs spread by 0.02 to 0.04 dex in speed at 30 kpc, less than measured. In UniverseMachine star-forming galaxies are hardly more alike than the recipe (0.22 and 0.30 above 10^10.5), so simulations differ. Simba's own weakness is the level: its discs turn 0.03 to 0.08 dex faster than the law's canonical forecast at 30 kpc, while the measured ones turn slower.

**So A1's lead is a lead over recipes built for all galaxies, not over halos.** What stays: the law gives a straight, thin line with nothing adjusted; halos give one if discs are a tidy subset.

On alt the law alone misses its own limit (18.9 against 15.0): it leads there because the recipes do worse, not because it fits.

## Addendum A2: the law against two complete simulated skies (rules in ADDENDUM_A2.md, frozen before their program existed)

3,310 discs above ordinary mass 10^9.5. Each sky is taken as it comes; nothing is adjusted to the discs.

| | canonical | alt |
|---|---|---|
| **word** | **NO CHOICE, FRAGILE** | **NO CHOICE, FRAGILE** |
| law ahead of Simba | +1.9, CANNOT TELL | -4.6, CANNOT TELL |
| law ahead of UniverseMachine | +32.9, LAW NEARER | +26.4, LAW NEARER |
| misfit: law / Simba / UniverseMachine | 11.2 / 13.1 / 44.1 | 17.7 / 13.1 / 44.1 |
| variants with another word | u3, u6: LAW AHEAD OF BOTH SKIES | u3: LAW AHEAD OF BOTH SKIES; u1, u5: A SKY IS AHEAD |
| second program, blind (3,317 discs) | NO CHOICE, FRAGILE: Simba -2.9, UniverseMachine +35.1 | NO CHOICE, FRAGILE: Simba -9.7 (the bar is -10), UniverseMachine +28.4 |

- **One complete sky of ordinary halos, Simba, describes the line and the spread of these discs as well as the law.** By the meaning fixed beforehand this closes the level, the bend and the spread of disc speeds as a way to choose.
- Simba needs the halo freedom the rules allow it. Without it (u3) it loses by 25 and 18, because its big discs turn 0.07 dex too fast. With its turning galaxies only (u1), or above 10^10 only (u5), it leads, on alt by more than the bar.
- UniverseMachine fails on the spread of the giants (27.9 of its 44.1), as the recipes do. Halos of its star-forming galaxies are not alike enough.
- Smallest spreads allowed, at 10^10.6 / 10^11.1: law 0.019 / 0.018, Simba 0.037 / 0.037, UniverseMachine 0.043 / 0.058; measured 0.040 / 0.049.

**The blind second program** (`BLIND_A2/REPORT.md`) finds the same words. Its variants: canonical u6 LAW AHEAD OF BOTH; alt u1, u4, u5 and u8 A SKY IS AHEAD. What it adds:
1. On alt the word stands on a knife-edge; a careful program with slightly different open choices could cross the bar.
2. Against Simba the level decides, and against the law: the law needs shared errors that cost it 9.1 of its 11.6 (15.1 of 18.4 on alt), Simba 2.5 of 8.7. In shape alone the law is slightly better.
3. UniverseMachine loses by spread alone, nearly all of it above 10^11: a loss of its wide halo masses, not of halos as such.
4. Star masses after McGaugh instead of the atlas's move Simba from -3 to +16.

What line and spread cannot decide, the gas share of discs of equal mass can test: `../GSH1_gas_share_of_equal_discs/`.

## Limits

One line width per galaxy, no radius: the ring is set by a rule. The width rule rests on 44 galaxies, mostly between 60 and 230 km/s. 

**The blind second program** (`BLIND/REPORT.md`, 3,645 discs) gives the same words in both parts and nearly the same numbers: law ahead by -1.0 / +27.1 / -0.4 / +5.6 on canonical with the same reading of the mean, +47 / +124 / +224 / +87 in A1. Its objections, strongest first:
1. **At one mass, gas-rich discs turn slower than the law says** (about -0.09 dex against -0.02 for gas-poor ones). Splitting each step in three by gas share gives BENDS, HALOS LEAD on both footings. Found after seeing the data; followed up in its own lane.
2. The slope of the width rule: 0.95 or 1.00 instead of 0.896 gives BENDS on both. Its own crude refit gives 0.94.
3. The star-mass error: 0.18 gives BENDS on both.
4. Beyond 40 Mpc only: BENDS on both, because nearby dwarfs hold up the law against the count halos.
5. A1 hangs on the scatter of halo mass in the four steps above 10^10.5; below, STILL CANNOT TELL.

Files: `dsc2_build.py` (table), `dsc2_width.py` (width rule), `dsc2.py` (check, run, variants), `dsc2_after.py`, `dsc2_spread.py` (A1), `dsc2_alike.py`, `dsc2_sims.py`, DEPARTURES.md.
Sources: Haynes et al. 2018; Durbala et al. 2020; Moustakas et al. 2023 (atlas); Moster et al. 2013; Behroozi et al. 2013; Mandelbaum et al. 2016; Dutton & Maccio 2014; Wang et al. 2016; Desmond 2017; Ferrero et al. 2017; Glowacki et al. 2020; Dave et al. 2019 (Simba); Behroozi et al. 2019 (UniverseMachine).
