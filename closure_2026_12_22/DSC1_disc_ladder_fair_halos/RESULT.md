# DSC1 result: across 210 discs the law forecasts outer speeds better than four halo recipes set up fairly, but the lead is fragile and comes mostly from SPARC. Discs do not exclude halos

2026-12-22. Rules `FROZEN_CRITERIA.md` (committed alone in 982b840bc3, before the program) and `ADDENDUM_A1.md` (6288e9a755). A join of data known before, not a blind test.
Information only; adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.

| | canonical | alt |
|---|---|---|
| **frozen word** | **LAW LEADS, FRAGILE** | **LAW LEADS, FRAGILE** |
| second program, blind | LAW LEADS, FRAGILE | LAW LEADS, FRAGILE |
| lead over the record's counted halos (-2 ln L) | +75 | +72 |
| over Moster et al. 2013, scatter averaged | +48 | +45 |
| over halos weighed by lensing round blue galaxies | +36 | +32 |
| over Behroozi et al. 2013, scatter averaged | **+16** | **+13** |
| the word changes with | v1, v7, v8, v10 | v1, v4, v7, v8, v10, v11 |

## In plain words

The law has no number adjusted to any of these galaxies here; its a0 was set earlier, on discs like SPARC's. It holds on every rung: small discs to giants.
Halo recipes hold as well, within their own larger freedom, but fit less closely.

| mean miss, dex in speed (canonical) | SPARC, 115 | Apertif, 77 clean | super spirals, 18 | **far-out giants, 25** (A1) |
|---|---|---|---|---|
| law | -0.001 | -0.002 | +0.076 (1.9 errors) | **+0.002 +- 0.011 +- 0.027** |
| count | +0.047 | +0.030 | +0.064 | -0.042 (1.2 errors) |
| moster | -0.003 | +0.010 | -0.051 | -0.105 (1.7) |
| behroozi | -0.015 | -0.014 | -0.014 | -0.088 (1.7) |
| lensing | +0.006 | +0.014 | +0.050 | -0.031 (0.7) |

Far-out giants: star mass from 10^10.8, last ring beyond 30 kpc, picked by those two numbers only; most are SPARC galaxies, so this column is not independent of the first two. Every model HOLDS there by the rules.

## The blind second program (`BLIND/REPORT.md`)

Same word on both footings. Its first sample held one galaxy with a broken starlight row (UGC 1750), which this program had left out; without it (207 discs) and with the same reading of "mean halo mass" its leads are +73, +49, +17, +36 (canonical), against +75, +48, +16, +36 here.

**"Mean halo mass" can be read two ways.** Here it is the mean of the log. With the log of the mean mass the lead over Behroozi's halos is +38 / +35 instead of +16 / +13, over Moster's +59 / +55; count and lensing do not move. The word is the same; without SPARC it stays a tie (-1 / -4 for Behroozi).

**Its sharpest point: the lead is over recipes that start from star mass, not over halos.** Let halo mass follow ORDINARY mass as a power law (about M^0.72, two free numbers) and the lead is +2.9 / -0.8: CANNOT TELL. It chose that form after seeing the data.

## Why this does not settle it

1. **Without SPARC the lead is gone where it matters** (95 galaxies, v8). Behroozi's halos are then ahead by 8 (canonical, CANNOT TELL) and 11 (alt, HALOS LEAD). The law still leads the other three on canonical.
2. **The lead over Behroozi's halos fits neither side.** It is +16; made-up skies give +32 to +77 if the law is true and -78 to -18 if those halos are. Something in the errors, or in both models, is not right yet.
3. **Super spirals pull against the law:** they turn 19 per cent faster than it says, 1.9 errors (alt 15 per cent, 1.6). SYN2 found the same.
4. **The clean cut on Apertif** was chosen after the law's misses were seen (APF1). With all 178 galaxies: DISCS CANNOT TELL.
5. **Five farthest galaxies** of each model removed: CANNOT TELL against Behroozi.

## What stands up

- **Freedom does not rescue the halos on the full ladder** (`dsc1_after.out`): with overall mass, slope with star mass and concentration all free, the four are still behind by 11 to 41, the law with nothing free. Without SPARC that shrinks to +4, +8, -9, +5: a tie.
- **The law asks for nothing more.** Left free, its a0 goes to 8.3e-11 m/s^2 (about 17 per cent), gaining 0.6. Canonical lies 0.8 errors above that, alt 1.9.
- **Its misses go with nothing:** not radius, pull or gas share at given star mass. The counted halos' misses go with gas share (chance 1.6e-8).
- **The mean relation turned round** (without scatter) makes giants' halos too heavy; the law leads those by 71. That is no evidence and is not counted.

## Halos made fairer still (after the fact, `dsc1_fairer.out`)

Star masses are measured with error, and on the steep giant end that alone makes halo forecasts too fast. The frozen halos left this out. With it:
- all 210: lead over moster +40 / +36, over behroozi +15 / +11 (canonical / alt): still LAW NEARER;
- without SPARC: +5 / +2 and -9 / -12: CANNOT TELL, and HALO NEARER for behroozi on alt;
- far-out giants: moster and behroozi overshoot by 0.08 dex, only 1.3 to 1.6 errors.

## What would settle it

Fresh giants of star mass above 10^10.8 with hydrogen speeds beyond 30 kpc, picked by star mass and not by speed. In made-up skies (`dsc1_need.out`, fresh galaxies only) about 30 of them part the law from Behroozi's halos (law true +18 to +57, halos true -41 to +11) and about 60 part it from halos weighed by lensing (+37 to +63 against -11 to +29). On disk there are 5.
More of the same will not help by itself: the numbers would already suffice to choose if the errors were all understood (point 2 above).

## Files

`dsc1.py`, `dsc1_canonical.out`, `dsc1_alt.out` (frozen), `dsc1_variants_*.out`, `dsc1_check.out` (made-up ladders), `dsc1_far.py/.out` (A1), `dsc1_after.py/.out`, `dsc1_fairer.py/.out`, `dsc1_need.py/.out` (after the fact, decide nothing), `halo_counts.csv`, `DEPARTURES.md`, `BLIND/`.
