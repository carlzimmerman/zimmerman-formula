# GOC1 result: UNDECIDED by its own rule, leaning to gas that light clusters lost and that now sits around them

**Graded word, light clusters: UNDECIDED [FRAGILE].** The gas share just outside is higher than the weighed share inside by 2.8 sigma; the frozen line was 3. With a fault of the map removed (below) it is 2.5, and 2.0 in the blind second program. Part 2 (X-ray gas read too low?): **X-RAY GAS SOUND [FRAGILE]**, NO POWER once that fault is removed.
Criteria `1b57d9dba0`, amendment A1 `1d012208cc` (before any cluster was read). Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. No number here uses a0, so both footings read the same. Clusters still count neither for nor against form B: standard cosmology predicts the same gas.

## What was measured
The gas around 1,931 eRASS1 clusters, weighed by the pressure its weight causes (ACT DR6 map). Shares are in units of the full cosmic baryon share of the total mass. Thermal pressure only, so the weighed shares are floors. "Edges cut" leaves out the map's faded borders (found by the blind program, so after the fact) and is the better version.

| M500 (1e14) | X-ray gas inside R500 | weighed inside, as frozen | weighed 1 to 2 R500, as frozen | same, edges cut | same, blind program | out - in, sigma: frozen / edges cut / blind |
|---|---|---|---|---|---|---|
| light, 0.5-1.5 | 0.36 | 0.21 +- 0.11 | 0.79 +- 0.12 | **0.76 +- 0.12** | 0.68 +- 0.12 | 2.8 / 2.5 / 2.0 |
| middle, 1.5-2.5 | 0.43 | 0.36 +- 0.08 | 0.79 +- 0.09 | **0.76 +- 0.10** | 0.75 +- 0.11 | 3.0 / 2.6 / 2.3 |
| heavy, above 2.5 | 0.58 | 0.54 +- 0.04 | 0.61 +- 0.05 | **0.56 +- 0.03** | 0.55 +- 0.03 | 1.3 / 0.9 / 0.6 |

With a simulated share of turbulence the outer shares are 0.97 / 0.99 / 0.78 as frozen (light with edges cut 0.94). A mass-scale error of 0.05 dex moves all weighed shares by 24 % together; it does not change which is larger.

**In words:** inside R500 light and middle clusters hold about 40 % of a full share of gas, in the next shell out about 75 %. Heavy clusters hold the same share inside and outside.

## What it says about each explanation
| explanation | predicted share 1 to 2 R500, light bin | verdict here |
|---|---|---|
| A. gas lost from the inside | 0.92 or more | **fits best**: 0.7 to 0.8 (+- 0.12) as a floor, 0.94 to 0.97 (+- 0.17) with turbulence |
| H. light clusters never had the full share | as inside | disfavoured: 2.0 to 2.8 sigma as graded |
| B. the law's own pull added to the cold share | about 0.3 | disfavoured: 3 to 4 sigma, about 2 with the mass-scale error |
| C. X-ray gas read 0.14 dex too low | weighed gas inside 1.38 times X-ray's | not supported, not excluded here; CLD07 found eRASS1's gas right against XMM and Chandra |
| D. lensing scales of the surveys | shifts all shares together | heavy clusters: the catalogue's masses fit (weighed over X-ray gas 0.93 +- 0.05; 0.75 of the mass would give 1.40). Light ones: no power, but the rise survives true masses of 0.75 to 1.1 of the catalogue's (2.3 and 3.0 sigma as frozen, 2.1 and 2.7 with edges cut) |

- **Is all of the lost gas there?** Cannot be told. A light cluster misses 0.43 of its full share inside, about 8e12 M_sun. Spread out to 4 R500 that needs a shell share of 1.18; with turbulence 0.97 +- 0.17 is found at 1 to 2 R500 and 1.17 +- 0.39 at 2 to 4 R500. All of it inside 2 R500 would need 1.50, which is 2 to 3 sigma off.
- **Still open:** pushed out or never let in (the same gas outside either way), and cold clumps hidden inside.
- **Rule 5 as written:** gas and stars never exceed the full share: inside 4 R500 0.63 / 0.62 / 0.58 (+- 0.14 to 0.18), with turbulence 0.85 / 0.79 / 0.74. No bin reads TOO MANY BARYONS. Nothing here proves that the budget closes.

## Published measurements, same question
| sample | share inside | share outside |
|---|---|---|
| 680 eROSITA clusters, 2.6e14 (2509.25317v2), from their printed, clumping-corrected shares | 0.65 (R500) | 0.96 (R500 to r200m); no errors given |
| 25 groups, 2.5e13 (2608.17735) | 0.28 | 0.58 +- 0.11 to 0.15 (R500 to R200) |
| kSZ over lensing, DESI galaxies (2609.22466v3): counts every free electron, no X-rays, no pressure | 0.16 +- 0.03 (LRG bin 1, inside 1.5 R500) | 0.80 +- 0.12 (1.5 to 5 R500) |

One share at all radii is refused by the kSZ tables (p 6e-6 for LRG bin 1, 1e-5 for BGS; diagonal errors). For BGS the lensing fit is poor (chi-square 49 for 6), so its shells are not quoted. These are lighter systems than the light bin.

## Checks
- KA1, KA2 and KA3 pass (geometry; planted shares back within 0.03; heavy bin 1.13 against X-COP's 1.26). Both mutations bite.
- **Empty sky gives zero.** The blind program stacked 100 sets of empty places: out - in averages -0.04 +- 0.02 (light), 0.00 +- 0.01 (middle), -0.01 +- 0.00 (heavy). One light set scatters by 0.23 where the quoted error is 0.21, so the light bin's sigmas above are about 10 % too high.
- **Blind second program** (written from the criteria alone, without seeing this one): the light and middle bins agree within 0.9 sigma, as asked. The heavy bin's outer share did not (0.61 against 0.55 +- 0.03, 1.9 sigma). The cause is the faded edges, which that program found and cut; with the same cut all six numbers agree within 0.7 sigma. Same word: UNDECIDED. Its light-bin result hangs on few clusters: without the 5 that raise out - in most it is 1.0 sigma, without the 5 that lower it most 3.2.
- **Known answers on the eROSITA stack: no single reading passes both.** With the paper's fitted profile I get back their 0.65 and 0.80 (0.71, 0.72: PASS), but the pressure-weighed gas in the shell is 0.65 +- 0.06 of theirs (KA4 wants 0.67 or more: FAIL). With their rounded density at r200m KA4 passes (0.81 +- 0.08) and the shares fail (0.57, 0.58). With turbulence the ratios are 0.81 and 1.01.
- Zero level of the map, measured on 3,107 empty places as one number: it agrees with the fitted one (1.7 sigma apart in the light bin, closer in the others) and moves the light bin from 2.5 to 2.3 sigma. (`goc1_extra.py` first subtracted the empty places ring by ring, which gave 1.7; that adds noise as large as the stack's own.)
- Stress test (post hoc): wrong centres, beam, faint cores, mixtures, chance alignments, outflowing gas and halo shape raise out - in by 0.14 at most when the truth is 0.

## What weakens it
1. **Faded map edges.** Next to its blank areas the map fades to nothing over about 70 arcmin. My good-pixel rule let some of that in, with too much weight.
2. **The halo's shape outside R500.** Concentration x 0.7 gives 1.8 to 2.1 sigma, x 1.4 gives 3.2 to 3.5.
3. The catalogue's masses: KiDS reads 0.74 +- 0.14 of them in the light bin, HSC and DES about 1.
4. My power estimate in the criteria was too good (A1). With the gas truly there the rule finds it in 48 to 90 % of mocks; with it absent, never.

## What strengthens it (post hoc, not a word)
Light and middle clusters together (0.5 to 2.5e14), edges cut: out - in 3.5 sigma, 3.1 in the blind program. Outer share against the X-ray gas inside: +0.32 to 0.35 (+- 0.08), 4.1 to 4.3 sigma. This takes the X-ray gas as right.

## Found on the way
The map's blank areas are not zero but smooth at 1e-8, and a "not zero" check misses them. Counted for older lanes that used that check: KiDS lenses of GH3 to GH5 0.1 % blank (fine); FR3 45 % of its 607 clusters (its graded ratio is unchanged, since blank places dilute all radii alike; an amplitude from it would be about half); GO1 28 of 220 selected groups. Not counted: GO2 (a quarter of its box is blank) and the DESI centrals of GH5, files not on disk. ESZ1 had its own noise check.

## What would settle it
The same stack with about half the noise: the eROSITA density stack split by cluster mass, or a deeper pressure map. The northern strip of the present map (394 MB, not on disk) adds only 19 % weight in the light bin. For how much of the lost gas is there: kSZ of clusters out to 8 R500.

Run: `python3 goc1_extract.py` (15 s), `goc1.py checks`, `goc1.py`, `goc1_power.py`, `goc1_published.py` (each under 15 s). Written after the result was seen: `goc1_extra.py`, `goc1_stress.py`, `goc1_edge.py` (25 s), `goc1_blank_count.py`.
