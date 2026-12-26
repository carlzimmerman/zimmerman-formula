# CGS1 result: companions of gas-rich discs move slower too

2026-12-24. TEST lane, frozen page committed alone (aa4cfac99a). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a particle.

## Word, both footings, both programs
**THE PULL GOES WITH THE STARS, FRAGILE.** Not strict: the first program had the law just outside 3 errors, the blind one on the line, and the weaker counts.

| slope of the companions' log speed with log gas over stars, at equal ordinary mass | value |
|---|---|
| this program | **-0.059 +- 0.017** |
| blind program (`../CGS1B_blind_companions`) | **-0.051 +- 0.018** |
| the law's miss on the discs' own line widths (GSH1), for comparison | -0.062 +- 0.019 |

| model, as it should read | value | miss, this program | miss, blind |
|---|---|---|---|
| the law on ordinary matter alone | +0.015 | **-3.5** | **-3.1** (-2.5 with its own reading line) |
| halos by star mass: lensing / Moster / Behroozi | -0.046 / -0.060 / -0.052 | -0.6 / 0.0 / -0.3 | -0.3 / +0.3 / 0.0 |
| calm-charge form, eta 2, lam 0 / 0.47 | -0.028 / -0.031 | -1.3 / -1.2 | -1.1 / -0.9 |
| calm-charge form, eta 0 (supply not tied to stars) | +0.015 | -2.9 | not done |
| halos by ordinary mass | +0.017 | -3.0 | not a word |

10,446 companions 30 to 300 kpc from 6,893 lone discs with measured hydrogen. Middle speed spreads, strangers taken off, at one ordinary mass: 109 +- 3 (gas-poor third), 99 +- 2, 95 +- 3 km/s (gas-rich third).

## What it says
- **SWI3's way out gets narrower.** The slow edges of gas-rich discs could have been misread hydrogen speeds. Companions never touch that gas, and they show a trend of the same size. A misread edge does not do that.
- **It does not prove that the pull goes with the stars.** Two doubts below could each take the result away.
- **The calm-charge form is neither helped nor hurt** if its supply goes with the stars (eta 2). With eta 0 it shares the law's strain.

## The two doubts
1. **It leans on discs with a big neighbour not far off.** Nothing big within 300 / 500 / 700 / 1,000 / 1,400 kpc gives -0.095 / -0.059 / -0.043 / -0.041 / -0.020 (errors 0.016 to 0.023). Blind: -0.086 / -0.050 / -0.028 / -0.022 at the first four, +0.024 +- 0.033 at 1,500. Hosts whose nearest such neighbour is at 500 to 700 kpc give -0.135 +- 0.042 (blind -0.143 +- 0.040), all others -0.044 +- 0.019 (blind -0.028 +- 0.018). In Simba the slope does not drift this way. A slope on crowding, or on the distance to that neighbour, in the fit does not remove b (-0.064 and -0.059). So it is a doubt, not an explanation. **For the loneliest discs the test cannot tell.**
2. **Star masses wrong in step with gas share.** Random errors are in the forecasts; an error that goes with gas share is not. If the stars of gas-rich discs were too heavy in the list by 0.2 dex per factor ten in gas share, the law would be back within 2 errors; 0.4 would give all of b. GSH1's list of known causes reaches about 0.08. **The same error would also make the discs' own trend,** so the two tests are not fully independent: they share the star masses. SWI2 weighed the stars by the inner rotation instead and still found the edges low.

## Rows
Counted, 20: **one changes the word here** (companions beyond 4 arcmin, -0.029 +- 0.019, CANNOT TELL), **two in the blind program** (that one, and lone out to 700 kpc), four with the blind program's own reading line. All 31 rows here, shown ones included, have b below zero (`cgs1_rows.out`). Redder and bluer half at like star mass: -0.064 and -0.063 +- 0.027. With a slope on colour in the fit -0.050 +- 0.019 (blind -0.037 +- 0.019).

## Attack
- **Companions' hydrogen counted as the host's** (`cgs1_after.out`). A blended companion drags the host's hydrogen redshift towards its own. The drag is seen: 0.21 of the speed between them inside 1 arcmin, 0.09 at 2.5 to 3, and from 3.5 arcmin on the 0.03 to 0.07 that errors of the optical redshift make by themselves. Added whole to made-up skies out to 6 arcmin it moves b by 0.01 at most. The blind program's hosts with an empty beam give -0.053 +- 0.021. Not the cause.
- **Why b falls beyond 4 arcmin** is not explained. The 3 to 4 arcmin ring alone gives -0.128 +- 0.029, the farther ones -0.029 +- 0.025 and -0.039 +- 0.030; a chance high in one ring would do it.
- **The reading line.** Here read = 0.91 x true + 0.012 (again with other seeds: 0.86 to 0.89, +0.006 to +0.016). The blind program's skies: 0.78 and 0.000. The word is the same with either; with the blind line the law is strained, not broken.
- **Floor:** a share free by gas share takes part of the signal. One share per ring gives -0.079 (blind -0.071). The frozen choice is the careful one.
- **Not blind in full:** companions of blue galaxies were known to be slower than those of red ones (RBS1).
- **Many looks:** some 40 readings per program after the word. A single one at 2.5 errors means little, the loneliness drift included.

## Shown, no word: the level
Read speeds are 1.05 to 1.11 times the law's own at every ordinary mass (`cgs1_after_level.out`). Planted in Simba and read the same way: the law 1.31 to 1.14, lensing halos 0.79 to 1.25, the calm-charge form at eta 2 0.54 to 1.05. The even level is what the law's fourth-power rule gives, and the calm-charge form looks too slow round light discs. But about a third of the companions there are strangers with like speeds, and Simba's sky is not this one, so the level grades nothing. It is a pointer for a lane of its own.

## Added the same day, after eleven more lanes ([GPN1](../GPN1_gas_puzzle_many_ways/RESULT.md))
- **Doubt 1 has grown.** Fresh hosts with gas share told from light and a big galaxy 300 to 1,000 kpc away give -0.261 +- 0.039, more than any model can make: probably the neighbour's own companions, counted as the host's (LPG1). In this lane's own sample nearness of a big neighbour takes 18 +- 8 per cent of the trend (CAR1). The fresh loneliest discs give -0.020 +- 0.035 and decide nothing.
- **Doubt 2 has shrunk.** Stars weighed by motion show no error in step with gas share: -0.08 +- 0.10 where 0.41 would be needed (SWJ1; canonical, FRAGILE; alt cannot tell).
- **The level is no hint against the calm-charge form** (CSL1): on four simulated skies a perfect law does not read 1 either.

**Added 2026-12-25 ([NCZ1](../../closure_2026_12_25/NCZ1_are_the_neighbours_companions_counted/RESULT.md)):** doubt 1 was put to the test by taking big neighbours' companions out. NOT REPEATED as a word (first program: they do not make the trend; blind second: cannot tell). Both agree that the neighbours' own companions, taken narrowly, do not make most of it. The lean on hosts near big galaxies stays, cause not found. This page's word and its FRAGILE stand.

## What would settle it
- Loneliest discs with three to four times as many companions (DESI's later releases).
- Star masses good to 0.05 dex between gas-poor and gas-rich discs, by a way that does not use colour.
- Resolved gas maps for SWI3's question (BIG-SPARC).

No rerun of this test on the same catalogues.

Files: `FROZEN_CRITERIA.md`, `DEPARTURES.md`, `cgs1_lib.py`, `cgs1_look`, `cgs1_models` (forecast, power), `cgs1_simba`, `cgs1_plant`, `cgs1` (checks, word, rows), `cgs1_after`, `cgs1_after_place`, `cgs1_after_level`, `cgs1_after_blind`; big files in `_external_data/cgs1/`.
Termination line: CGS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
