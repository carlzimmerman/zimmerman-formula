# GOC1 result: UNDECIDED by its own rule, leaning to gas that light clusters lost from their insides

**Followed up on 2026-12-22 by `closure_2026_12_22/GOC2_deeper_pressure_map/RESULT.md`:** on a second telescope's map the rise just outside is weaker (1.4 sigma; word SHORT OUTSIDE TOO [FRAGILE]); both telescopes together give 0.68 +- 0.06 of a full share outside against 0.42 inside (4.5 sigma, after the fact). Then `closure_2026_12_22/GOC3_unused_clusters/RESULT.md` asked 912 light and medium clusters that neither lane had read: SHORT ONLY INSIDE [FRAGILE], 5.0 sigma, 4.3 with the clusters' single mass errors taken off (they make the outside read a few hundredths high here too); strong in distant clusters, weak in near ones. Published X-ray densities of the same clusters show light ones hardly short of gas outside R500, so the effect was known. Read the three together.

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

**In words:** inside R500 light and middle clusters hold about 40 % of a full share of gas, in the next shell out about 75 %. Heavy clusters hold the same share inside and outside. So the shortage of light clusters ends at R500: just outside they hold at least as large a share as heavy ones.

## What it says about each explanation
| explanation | predicted share 1 to 2 R500, light bin | verdict here |
|---|---|---|
| A. gas lost from the inside | 0.92 or more | **fits best**: 0.7 to 0.8 (+- 0.12) as a floor, 0.94 to 0.97 (+- 0.17) with turbulence |
| H. light clusters never had the full share | as inside, or up to 1.26 times that (the rise X-COP finds in heavy clusters) | disfavoured: 2.0 to 2.8 sigma as graded, 1.5 against the 1.26 (blind program); more in the better fit below |
| B. the law's own pull added to the cold share | about 0.3 | disfavoured: 3 to 4 sigma, about 2 with the mass-scale error |
| C. X-ray gas read 0.14 dex too low | weighed gas inside 1.38 times X-ray's | not supported: relative to heavy clusters the better fit below reads 0.65 +- 0.15 (post hoc, 5 sigma from 1.38). CLD07 found eRASS1's gas right against XMM and Chandra |
| D. lensing scales of the surveys | shifts all shares together | heavy clusters: the catalogue's masses fit (weighed over X-ray gas 0.93 +- 0.05; 0.75 of the mass would give 1.40). Light ones: no power, but the rise survives true masses of 0.75 to 1.1 of the catalogue's (2.3 and 3.0 sigma as frozen, 2.1 and 2.7 with edges cut). The outer share over the X-ray gas inside hardly feels the mass scale: 2.03 +- 0.27, and 2.18 +- 0.27 at 0.75 of the masses |

- **Is all of the lost gas there?** Cannot be told. A light cluster misses 0.43 of its full share inside, about 8e12 M_sun. Spread out to 4 R500 that needs a shell share of 1.18; with turbulence 0.97 +- 0.17 is found at 1 to 2 R500 and 1.17 +- 0.39 at 2 to 4 R500. All of it inside 2 R500 would need 1.50, which is 2 to 3 sigma off. For light clusters no method here finds more than a full share just outside, so no pile-up is seen. In groups of about 2e13 M_sun a count of free electrons reaches the full share further out (2507.14136).
- **Blown out after falling in, or never let in?** Open; the gas outside looks the same. Rule 5 as written counts baryons that fell in, so it needs the first. One hint: in the December X-ray model light clusters hold their gas until redshift 0.6 and lose it later, but its authors call that track weakly supported.
- **Could it have been blown out?** Lifting 8e12 M_sun takes 1.3 to 2.5e62 erg: 4 to 18 % of what the black holes in the cluster gave off, 2 to 4 times all its exploding stars (`goc1_energy.py`, order of magnitude). Possible, not cheap.
- **Cold gas hidden inside:** unlikely. Counts of free electrons see cold ionised gas too and find only 0.16 to 0.38 of a full share inside lighter groups. Not measured at this mass.
- **Rule 5 as written:** gas and stars never exceed the full share: inside 4 R500 0.63 / 0.62 / 0.58 (+- 0.14 to 0.18), with turbulence 0.85 / 0.79 / 0.74. No bin reads TOO MANY BARYONS. Nothing here proves that the budget closes.

## Published measurements, same question
| sample | share inside | share outside |
|---|---|---|
| 680 eROSITA clusters, 2.6e14 (2509.25317v2), from their printed, clumping-corrected shares | 0.65 (R500) | 0.96 (R500 to r200m); no errors given |
| 25 groups, 2.5e13 (2608.17735) | 0.28 | 0.58 +- 0.11 to 0.15 (R500 to R200) |
| kSZ over lensing, DESI galaxies (2609.22466v3): counts every free electron, no X-rays, no pressure | 0.16 +- 0.03 (LRG bin 1, inside 1.5 R500) | 0.80 +- 0.12 (1.5 to 5 R500) |
| **read after the result:** the eRASS1 clusters in four mass tracks, by X-ray light (2612.13134, 8 December), my evaluation of their formula: M500 about 0.7 / 2.1 / 6.5 / 21e14 | 0.34 / 0.44 / 0.52 / 0.68 | 0.95 / 0.98 / 1.04 / 1.18 (1 to 2 R500); 0.64 / 0.66 / 0.70 / 0.78 if clumps make the density there 1.5 times too high; no errors given |
| **read after the result:** kSZ over CMB lensing, DESI groups, about 2e13 (2507.14136) | about 0.3 (R200m), no error printed | consistent with a full share beyond about 5 arcmin (main sample); a modest shortfall (extended sample) |
| **read after the result:** kSZ, groups below 1e14 M_sun/h (2510.12553v3) | 0.38 +- 0.11 (virial radius) | argued to be complete far out, not measured |

The December paper is the same clusters by another method, and shows the same: the inner share depends on the cluster's mass, the outer one hardly does. Its authors do not say where the gas went. They set the parameters by hand, and say low-mass clusters are short of gas at all radii against their universal profile (at 2 R500 so are the heavy ones: 0.59 to 0.65 of it on all four tracks).

One share at all radii is refused by the kSZ tables (p 6e-6 for LRG bin 1, 1e-5 for BGS; diagonal errors). For BGS the lensing fit is poor (chi-square 49 for 6), so its shells are not quoted. These are lighter systems than the light bin.

## Checks
- KA1, KA2 and KA3 pass (geometry; planted shares back within 0.03; heavy bin 1.13 against X-COP's 1.26). Both mutations bite.
- **Empty sky gives zero.** The blind program stacked 100 sets of empty places: out - in averages -0.04 +- 0.02 (light), 0.00 +- 0.01 (middle), -0.01 +- 0.00 (heavy). One light set scatters by 0.23 where the quoted error is 0.21, so the light bin's sigmas above are about 10 % too high.
- **Blind second program** (written from the criteria alone, without seeing this one): the light and middle bins agree within 0.9 sigma, as asked. The heavy bin's outer share did not (0.61 against 0.55 +- 0.03, 1.9 sigma). The cause is the faded edges, which that program found and cut; with the same cut all six numbers agree within 0.7 sigma. Same word: UNDECIDED. On 100 sets of empty places one of 1,200 single readings is beyond 3 sigma. Its light-bin result hangs on few clusters: without the 5 that raise out - in most it is 1.0 sigma, without the 5 that lower it most 3.2.
- **Known answers on the eROSITA stack: no single reading passes both.** With the paper's fitted profile I get back their 0.65 and 0.80 (0.71, 0.72: PASS), but the pressure-weighed gas in the shell is 0.65 +- 0.06 of theirs (KA4 wants 0.67 or more: FAIL). With their rounded density at r200m KA4 passes (0.81 +- 0.08) and the shares fail (0.57, 0.58). With turbulence the ratios are 0.81 and 1.01.
- Zero level of the map, measured on 3,107 empty places as one number: it agrees with the fitted one (1.7 sigma apart in the light bin, closer in the others) and moves the light bin from 2.5 to 2.3 sigma. (`goc1_extra.py` first subtracted the empty places ring by ring, which gave 1.7; that adds noise as large as the stack's own.)
- Stress test (post hoc): wrong centres, beam, faint cores, mixtures, chance alignments, outflowing gas and halo shape raise out - in by 0.14 at most when the truth is 0.

## What weakens it
1. **Faded map edges.** Next to its blank areas the map fades to nothing over about 70 arcmin. My good-pixel rule let some of that in, with too much weight.
2. **My two innermost shells cannot be told apart** (found by the blind program). The beam blends 0-0.15 with 0.15-0.3 R500 (correlation -0.999), and the best fit for light and middle clusters puts negative gas there. That inflates the error of the graded number.
3. **The weighed gas inside is too low to believe** in light and middle clusters: 0.58 and 0.64 (+- 0.06, 0.04) of the X-ray gas in the better fit, next to nothing within 0.3 R500. Radio sources, wrong centres or a too peaked mass model could do it. Comparisons with the X-ray gas are therefore the safer ones.
4. **The halo's shape outside R500.** Concentration x 0.7 gives 1.8 to 2.1 sigma, x 1.4 gives 3.2 to 3.5.
5. The catalogue's masses: KiDS reads 0.74 +- 0.14 of them in the light bin, HSC and DES about 1.
6. Gas at 2 to 4 R500 is partly still falling in, and pressure need not carry its weight: s_far and the count inside 4 R500 are not clean gas shares.
7. My power estimate in the criteria was too good (A1). With the gas truly there the rule finds it in 48 to 90 % of mocks; with it absent, never.

## What strengthens it (post hoc, not a word)
The same fit with no negative gas allowed, edges cut, map level measured (`goc1_nonneg.py`):

| | share 1 to 2 R500 | against the X-ray gas inside | against 1.26 times it | against the weighed gas inside |
|---|---|---|---|---|
| light | 0.73 +- 0.10 | 3.8 sigma | 2.9 | 4.7 |
| middle | 0.77 +- 0.09 | 3.7 | 2.5 | 4.8 |
| both together | 0.76 +- 0.08 | **4.6** | 3.2 | 6.0 |
| heavy | 0.56 +- 0.03 | -0.2 | -4.0 | 1.1 |

Heavy clusters read below the 1.26 because pressure alone is a floor: turbulence carries part of the weight outside.

- Outer share over the X-ray gas inside: 1.85 +- 0.18 for light and middle together, 0.99 +- 0.06 for heavy ones, 4.5 sigma apart.
- Light bin against the X-ray gas, over all variations: 2.3 sigma (dust-cleaned map) to 4.7; concentration x 0.7 gives 2.7.
- The blind program's own variants, against the weighed gas inside: 4.1 sigma with the inner shells joined, 4.3 with no negative shares.
- With the shells as frozen and edges cut, both together: 3.5 sigma against the weighed gas (blind 3.1), 4.1 to 4.3 against the X-ray gas.

All of this was chosen after the result was seen, so it does not replace the graded word.

## Found on the way
The map's blank areas are not zero but smooth at 1e-8, and a "not zero" check misses them. Counted for older lanes that used that check: KiDS lenses of GH3 to GH5 0.1 % blank (fine); FR3 45 % of its 607 clusters (its graded ratio is unchanged, since blank places dilute all radii alike; an amplitude from it would be about half); GO1 28 of 220 selected groups. Not counted: GO2 (a quarter of its box is blank) and the DESI centrals of GH5, files not on disk. ESZ1 had its own noise check.

## What would settle it
**The same stack on a deeper map, with these rules fixed first.** The South Pole Telescope's is public (SPT-3G D1, arXiv:2602.11279, NASA LAMBDA, one file of 135 MB, not on disk). Its field holds 374 light and middle clusters of this catalogue, 92 of them not used here. Mocks scaled to the present stack's real error (`goc1_next.py`) expect 3.1 to 4.8 sigma for the outer share against the X-ray gas if the gas is as read here, about 1 to 1.6 if light clusters only show the rise of heavy ones, and 0 if they never had it. Its scan filter has to go through the model. The northern strip of the present map (394 MB) would give about 2.3 sigma by itself. The eROSITA stack split by mass, which this file asked for, came out on 8 December, but without errors.

Run: `python3 goc1_extract.py` (15 s), `goc1.py checks`, `goc1.py`, `goc1_power.py`, `goc1_published.py` (each under 15 s). Written after the result was seen: `goc1_extra.py`, `goc1_stress.py`, `goc1_edge.py` (25 s), `goc1_blank_count.py`, `goc1_nonneg.py` (15 s), `goc1_energy.py` (1 s), `goc1_next.py` (25 s). The blind program: `blind/blind.py`.
