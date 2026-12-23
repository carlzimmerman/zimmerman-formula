# THQ1 RESULT: HALOS NEARER, FRAGILE, on both footings (first program; the blind second one is not in yet)

*Beside the word, as the rules demand: one simulation, Simba, carries the halo side. It was chosen as main rival because it is the only sky known to tie in level and spread. That is a choice after the fact.*

TEST lane. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Rules: `FROZEN_CRITERIA.md` (commit f5765d27df). A word counts only if the second program agrees; if not, the milder one stands.

## In plain words

We asked the same 7,904 galaxies three things at once. How fast do they turn? How much do they differ from each other? Does it matter how much of them is gas?

The law cannot answer all three together. What helps it with one answer hurts it with another. To come closest it wants half of all the measured gas to be missing. Nobody believes that.

Ordinary halos do much better. The simulated sky Simba stands far ahead of the law. But Simba is not perfect either: it misses its own bar by a little, because small galaxies differ from each other more than it says. That is why the word is "nearer" and not "holds".

No repeat with other choices turns the result towards the law. Five of fifteen make it harder on the law. The weak place is known, too: if we do not blame a model for too little difference between galaxies, and also drop one correction to the speeds, one of the two footings becomes undecided.

## The count

C is the misfit, penalties included. G is C of the sky less C of the law; below zero favours the sky.

| | C | own limit 99 / 99.9 per cent | C by new draws, nothing expanded | G canonical | G alt |
|---|---|---|---|---|---|
| law, canonical | **135.9** | 41.1 / 49.1 | 142.9 | | |
| law, alt | **152.0** | 42.6 / 50.7 | 162.7 | | |
| Simba | **45.9** | 40.7 / 48.7 | 46.3 | **-90.1** | **-106.1** |
| UniverseMachine | **56.4** | 40.8 / 48.8 | 53.8 | -79.5 | -95.6 |

| range of G in 40 made-up samples | law true | that sky true | word |
|---|---|---|---|
| Simba, canonical / alt | +19 to +75 / +11 to +75 | -107 to -39 / -119 to -41 | HALO NEARER / HALO NEARER |
| UniverseMachine, canonical / alt | +17 to +54 / +23 to +63 | -105 to -30 / -111 to -35 | HALO NEARER / HALO NEARER |

The law lies far beyond its 99.9 per cent limit. Simba lies between its 99 and its 99.9 per cent limit. So the strongest word is not reached.

**What each question adds** (C of all three less C without that one; in brackets C of that question alone):

| | level | spread | gas share |
|---|---|---|---|
| law, canonical | 71.9 (5.6) | 85.9 (54.5) | 41.8 (27.0) |
| law, alt | 85.0 (10.4) | 93.9 (57.2) | 55.0 (28.3) |
| Simba | 20.6 (12.3) | 18.7 (16.1) | 11.0 (9.2) |
| UniverseMachine | 10.4 (4.3) | 31.1 (26.2) | 26.0 (14.8) |

The parts do not add up to C, because the questions share their unknowns. For the law the level alone is no trouble (5.6). Beside the other two it costs 72. That is what this lane was built to see.

## The value every unknown takes (dex unless said; in brackets how many of its errors away)

| unknown | law, canonical | law, alt | Simba | UniverseMachine |
|---|---|---|---|---|
| star-mass error of one galaxy | 0.185 | 0.170 | 0.200 (edge) | 0.200 (edge) |
| star scale | +0.20 (+2.0) | +0.15 (+1.5) | -0.00 (-0.0) | +0.02 (+0.2) |
| its drift per factor ten | -0.017 (-0.6) | -0.013 (-0.4) | -0.013 (-0.4) | -0.016 (-0.5) |
| star mass per light with colour, per mag | -0.03 (-1.2) | -0.08 (-1.4) | +0.18 (-0.1) | +0.22 (+0.1) |
| molecular gas, share of star mass | 0.10 (-0.1) | 0.09 (-0.2) | 0.09 (-0.2) | 0.13 (+0.4) |
| **hydrogen scale** | **-0.29 (-4.8)** | **-0.34 (-5.7)** | -0.01 (-0.1) | -0.05 (-0.8) |
| **distance** | -0.049 (-2.5) | -0.052 (-2.6) | -0.008 (-0.4) | -0.010 (-0.5) |
| **width rule, level** | +0.025 (+2.5) | +0.026 (+2.6) | +0.006 (+0.6) | +0.005 (+0.5) |
| width rule, slope | -0.004 (-0.2) | -0.004 (-0.2) | -0.004 (-0.2) | -0.006 (-0.4) |
| width rule, lean | +0.009 (+1.1) | +0.011 (+1.4) | -0.002 (-0.2) | +0.014 (+1.8) |
| ring / its lean | +0.01 (+0.2) / +0.01 (+0.2) | +0.00 (+0.1) / +0.01 (+0.2) | -0.01 (-0.3) / -0.00 (-0.1) | -0.01 (-0.1) / +0.01 (+0.3) |
| layout leans, gas / stars | -0.013 (-0.5) / -0.001 (-0.1) | -0.012 (-0.5) / -0.001 (-0.1) | 0 / 0 | -0.009 (-0.4) / -0.002 (-0.2) |
| halo mass / concentration | none | none | -0.17 (-1.6) / 0 | -0.15 (-1.5) / -0.01 (-0.2) |
| penalties, together | 42.3 | 52.8 | 3.6 | 7.5 |

What is left after all this, by steps of ordinary mass (10^9.6 to 10^11.3), canonical:
- **Spread, seen less forecast.** Law +0.043 +0.035 +0.021 +0.016 +0.014 +0.015 +0.015 +0.021: too thin everywhere. Simba +0.034 +0.018, then within 0.006: too thin only for the two smallest steps.
- **Slope with gas share.** Law -0.001 +0.004 -0.027 -0.013 -0.014 -0.001 +0.011 +0.095. The last number (100 giants) is off by 0.08 to 0.10 in every model.

## Rows

HALO NEARER against Simba in all fifteen, on both footings. The word changes in five: always to THE LAW BREAKS, HALOS HOLD, never towards the law.

| row | discs | C law can. / alt | C Simba (99 per cent) | G Simba can. / alt | G UniverseMachine can. / alt | word, both footings |
|---|---|---|---|---|---|---|
| t1 lean not applied | 7904 | 114.6 / 127.6 | 52.7 (41) | -61.9 / -75.0 | -70.8 / -83.9 | same |
| t2 WALLABY's lean (-0.015 +- 0.017) | 7904 | 124.4 / 134.1 | 46.8 (39) | -77.6 / -87.3 | -77.4 / -87.1 | same |
| t3 no colour slope, no molecular gas | 7904 | 149.1 / 163.4 | 45.8 (44) | -103.3 / -117.6 | -90.3 / -104.6 | same |
| t4 both at the top | 7904 | 127.4 / 139.7 | 48.9 (41) | -78.5 / -90.7 | -78.4 / -90.7 | same |
| **t5 tilt 60 to 80** | 4499 | 100.8 / 112.0 | 33.6 (37) | -67.3 / -78.4 | -55.7 / -66.9 | **LAW BREAKS, HALOS HOLD** |
| t6 signal to noise 30 | 2041 | 112.1 / 121.7 | 44.5 (38) | -67.6 / -77.2 | -59.8 / -69.4 | same |
| **t7 above 10^10** | 6258 | 90.2 / 100.9 | 18.4 (33) | -71.8 / -82.5 | -57.2 / -68.0 | **LAW BREAKS, HALOS HOLD** |
| t8 ring 0.7 | 7904 | 128.9 / 139.9 | 48.0 (41) | -81.0 / -92.0 | -72.2 / -83.2 | same |
| t9 ring 1.4 | 7904 | 148.9 / 161.1 | 46.0 (43) | -102.9 / -115.1 | -94.7 / -106.9 | same |
| t10 z light | 8032 | 127.9 / 135.5 | 58.7 (42) | -69.2 / -76.8 | -80.1 / -87.7 | same |
| t11 no halo freedom | 7904 | 135.9 / 152.0 | 63.9 (42) | -72.0 / -88.1 | -72.2 / -88.3 | same |
| **t12 unmodelled error doubled** | 7904 | 61.6 / 71.1 | 19.1 (41) | -42.6 / -52.0 | -37.5 / -47.0 | **LAW BREAKS, HALOS HOLD** |
| t13 red ones out | 5305 | 126.4 / 136.2 | 49.0 (37) | -77.4 / -87.2 | -80.0 / -89.8 | same |
| **t14 ALFALFA alone** | 3306 | 57.7 / 66.1 | 27.2 (43) | -30.4 / -38.9 | -11.8 / -20.3 | **LAW BREAKS, HALOS HOLD** |
| **t15 both samples** | 11210 | 113.4 / 125.0 | 35.8 (43) | -77.6 / -89.2 | -53.3 / -64.9 | **LAW BREAKS, HALOS HOLD** |

In t10, t11 and t13 Simba is beyond its 99.9 per cent limit as well.

**No word, printed as the rules ask.** The law with a0 free wants ever smaller a0: C 104 at 5.6e-11, 92 at 4.2e-11, 81 at 2.8e-11 m/s^2 (the smallest tried), still beyond its limit. The halo recipes, taken as they are: lensing 53.9, Behroozi 61.3, Moster 62.8, count 96.3. So the law stands behind every halo model tried here, not only behind Simba; but no recipe is inside a 99 per cent limit of about 41 either.

## Controls

1. A true model lies inside its own 99 per cent limit in 40 (law, canonical), 38 (law, alt), 39 (Simba) and 39 (UniverseMachine) of 40 new samples.
2. Planted slope -0.050 comes back as -0.050 (law) and -0.048 (Simba); level +0.030 as +0.029; spread 0.050 as 0.050.
3. GSH1's slope of the law: -0.064 / -0.066 here, -0.062 / -0.065 there. DSC2's G: Simba +1.5 / -4.8 here, +1.9 / -4.6 there; UniverseMachine +36.0 / +29.6 here, +32.9 / +26.4 there.
4. Gas shares shuffled among discs of like mass: the gas-share part of G goes from -11.5 to +8.6 (made-up speeds) and from -30.7 to -1.8 (measured ones). The program exits 1.

## The biggest doubt: the spread

The rules charge a model for too little spread as much as for too much. Halos bring spread of their own. The law has none, so it must take it all from errors of star mass and tilt. If the real errors are larger than we think (tilt, width, warped or lopsided discs), the law is blamed for something it never spoke about. So the count was made again without that charge (`thq1_after.py`, after the fact, changes no word):

| only too much spread is charged | C law can. / alt (99 / 99.9 per cent, canonical) | C Simba (99) | G Simba can. / alt | would read, can. / alt |
|---|---|---|---|---|
| main count | 50.1 / 58.1 (34 / 42) | 27.2 (33) | -22.8 / -30.9 | THE LAW BREAKS, HALOS HOLD, both |
| with WALLABY's lean (t2) | 42.3 / 48.9 (35 / 43) | 27.7 (32) | -14.6 / -21.2 | HALOS NEARER / THE LAW BREAKS |
| ALFALFA alone (t14) | 36.8 / 45.0 (34 / 41) | 18.2 (36) | -18.5 / -26.8 | HALOS NEARER / THE LAW BREAKS |
| **lean of the width rule not applied (t1)** | 40.6 / 48.7 (34 / 41) | 30.7 (34) | **-9.9** / -18.0 | **CANNOT TELL** / THE LAW BREAKS |

So **three quarters of the gap is the spread**. The direction does not hang on it. The firmness does: without the spread's charge and without the lean, canonical is undecided by a hair. In all four counts the law, were it true, should have been ahead by at least 15; it never is.

Other doubts:
- All models take star-mass errors near the upper end of what is allowed (0.17 to 0.20 dex; DSC2 took 0.12). This too says that something else spreads the discs. With the one-sided charge the law takes 0.11, Simba 0.17.
- The two smallest steps keep Simba from holding. Above 10^10 its C is 18.4, below the mean of made-up samples.
- The level hangs on one rule from line width to speed, resting on 128 galaxies.
- When a model fits badly the expansion in the unknowns is off by up to 11 in C (law, alt). Counted without it, the words are the same.

## What it means, by the endings fixed beforehand

HALOS NEARER: the same direction as "the law breaks, halos hold", not enough to say it. Nothing follows for the framework by itself; whether to draw a conclusion is Carl's decision.

It was not blind to GSH1: these are its discs and its gas-share finding is one of the three questions. The count adds that no shared choice of unknowns mends it.

## Not done

- The blind second program is not in. Until it agrees, the word is provisional.
- No second full simulation besides UniverseMachine; no real tilt and width errors galaxy by galaxy beyond the listed ones.
- Cross terms between unknowns are left out of the expansion (checked at the end point only).

Files: `thq1.py` (all counts), `thq1_after.py` (after the fact), `thq1_check`, `thq1_known`, `thq1_mutate_fake`, `thq1_mutate_real`, `thq1_main`, `thq1_row_t1` to `t15`, `thq1_info`, `thq1_after_main`, `_t1`, `_t2`, `_t14` (.out to read, .json with all numbers), `DEPARTURES.md`. Data and simulations as in GSH1 and DSC2.
