# Reviewer B, part 2 (G14, G2, rows, shear, card)

2026-12-22. Part 1 (BLIND_B.md, 13:41) was written before any output was opened. Own code: `b_*.py`. Footings never pooled; numbers are canonical / alt.

## 1. Words

| | canonical | alt |
|---|---|---|
| G14, the lane's programs as they stand | PASS | PASS |
| **G14 by the letter** ("the equations above" in the code) | **FAILS** (C3) | **FAILS** (C3) |
| **G14 as I judge it, and the word for the card** | **FAILS** | **FAILS** |
| **G2** | **NOT DECIDED** | **FAILS**, tag FRAGILE |
| G10, G11, G12, G13 | FAILS, agreed | FAILS, agreed |
| raw shear (no gate) | EXCLUDED, sound | EXCLUDED, sound |

For the card (G14): *with the law's slope read where the action puts it, the frozen case of a three times weaker web pull costs +10.3 / +14.0 (line 4), and two independent sets of boxes miss the line at the centre (lane +4.8 / +6.1, review +11.1 / +14.4).*

Recipe and web seem to disagree only because the recipe reads the slope in the wrong place (error 1). With that put right, both give the same word.

## 2. Errors found

1. **`ttg1_lib.py` (web), used by `ttg1_cmb.py` and `ttg1_lens.py`: the law's slope is read at the wrong pull. Changes G14.**
   The action takes the slope at |grad phi|; the recipe takes it at Newton's pull of ordinary matter. In NWT9 the two are equal. The range term, added later, weakens grad phi: the true typical pull is 2.9 / 5.2 / 10.8 times smaller at z 0 / 0.5 / 1 (canonical), outside the frozen factor of 3 at z 0.5 and 1. A weaker pull means a steeper law, so light is bent harder.
   After the refit C2 reads +2.4 / +3.3 (+3.4 / +4.7 if averaged over a Gaussian web), n = 10 reads +1.1 / +1.7, and "3 times weaker" reads **+10.3 / +14.0 against 4**. The second calculation of C4 uses the same recipe, so it could not see this.
2. **`ttg1_box.py` (missing, law): the pull of waves longer than the box is added as Newton's pull, not weakened. The miss looks half as large; no word by itself.**
   At z 0.5 the 250 Mpc box adds 1.7e-3 a0 where the range term leaves 2e-6. That is more than the web's own pull, and it flattens the law. With it my boxes return the lane's (refit +6.2; lane +4.8, its two sets of random numbers +3.9 and +5.8). Without it: +11.1.
3. `ttg1_box.py`: the boxes' universe (h 0.674, matter 0.315) is not the refit's (h 0.687, matter 0.30), where the range term is about 6 per cent stronger at z 0.5. Makes the miss a little smaller. No word. My boxes use the refit's universe.
4. Not said on the page: the web's miss needs the real (non-linear) matter power, while the record's rule is linear lensing in graded numbers. The web's table laid on LINEAR matter power meets the line (-0.3 on both). That mixture is not a prediction, light follows the real matter; but it must be told.
5. DEPARTURES D4: "2.0 by the recipe" at k 0.3, z 0.5 is its value at k 0.2; at k 0.3 it is about 3.0. Text only.

Right, as far as I can see: who feels the law, the range term, lensing and ISW, the baseline, the fitting.

## 3. What I recomputed

| | mine | lane |
|---|---|---|
| lensing over standard, the lane's recipe, L 100 / 400 / 800, canonical | 1.038 / 1.119 / 1.212 | 1.039 / 1.121 / 1.217 |
| its cost, standard numbers / refit | +2.86 / -0.21 | +2.97 / -0.05 |
| lensing, slope at grad phi, canonical | 1.048 / 1.189 / 1.414 | - |
| same, alt | 1.054 / 1.218 / 1.482 | - |
| lensing, real web, canonical | 1.061 / 1.291 / 1.667 | 1.058 / 1.242 / 1.507 |
| same, alt | 1.070 / 1.336 / 1.775 | 1.066 / 1.278 / 1.584 |
| refit with the real web (line 4) | **+11.1 / +14.4** | +4.8 / +6.1 |
| tau there (measured 0.053 +- 0.007) | 0.028 / 0.018 | 0.037 / 0.030 |
| with the measured tau | +10.5 / +15.8 | +2.7 / +5.0 |
| with measured tau and direct lensing | +21.0 / +29.1 | +10.8 / +15.3 |
| my lensing integral on the lane's web table, canonical | +4.4 | +4.8 |

- My boxes: own particle-mesh code, two kinds of matter, the action's equations solved to about half a per cent. Light's power at z 0.5, k 0.2 / 0.4 / 0.8 is 2.13 / 5.4 / 10.4 in a 160 Mpc box and 2.15 / 5.6 / 10.4 in a 60 Mpc box. Adding a second set of random numbers moves the refit by 0.01.
- **Hardest doubts.** Pull 20 per cent weaker: +6.3 (canonical). All ordinary matter smeared over 1 Mpc at all times, stronger than any gas outflow I know, solved again in the boxes: **+4.4 / +6.0**, tau 0.033 / 0.024; with measured tau and direct lensing +11.9 (canonical). A cruder version of the smearing (slope held fixed) gives +3.5 / +4.7. On canonical that is the only one of my runs with the real web under the line.
- Is the refit fair? It is generous: no low-l polarization is in it, so lens power is paid for with tau.
- Growth (C4) holds: all matter at k 0.2 today +1.6 / +1.8 per cent in power.
- My blind guess of the cost was at least ten times too high; this likelihood likes a little more lensing. My blind rule stands: a pass at the centre with a miss at a frozen bracket is a miss, and the web outranks the recipe.

## 4. G2 (D8)

- The outside field is right: the slope is read at ordinary matter's pull, so ALL17's PASS does not hold for this action. My blind estimate has the same trend. Nothing was tuned.
- The rule was written after a hand estimate that already showed the outcome. It is still fair: it can only take the PASS away, and the five models are the record's.
- Canonical: 1 of 5 inside, the lightest. The central model misses by 0.004 (1.1574 +- 0.0026, mean of 52 populations, against 1.1614). NOT DECIDED is right.
- Alt: 0 of 5. Thin: in the lightest model one setting misses by 0.0015, and the mean of 52 populations is inside (1.1942 +- 0.0029 against 1.1917). The central model misses by 0.012, four errors. FAILS by the rule, FRAGILE.
- **One number, the mass of the Galaxy's disc, moves G2 and G3 in opposite ways.** At 1.26e-10 Saturn is at 0.959 / 0.995 of its line, at 1.10e-10 over it (1.064 / 1.101). So a lighter Galaxy does not rescue alt.

## 5. Rows (D13, D16)

- The four amounts are a fair spread of what the boxes allow. G10 to G13 fail with every one of them, so no word hangs on the choice. D16 is right: G13 fails through cluster shear (-9.0 / -9.8 errors) even where X-COP passes.
- Own SPARC row, raw tables, own halo recipe, 141 galaxies. Scatter with 0 / 0.25 / 0.55 / 0.77 / 1 of the cold halo: 0.070 / 0.079 / 0.100 / 0.116 / 0.133 dex, alt 0.070 / 0.084 / 0.107 / 0.123 / 0.140. My grader is simpler (floor 0.070, the lane's 0.054). Same trend as the lane's 0.076 to 0.115 and 0.084 to 0.125: even a quarter of a cold halo makes it worse.
- By hand, blind: Milky Way 241 to 248 km/s at 20 kpc (lane 249 / 255), clusters 0.11 to 0.16 dex too strong (lane 0.09 / 0.10), lensing 1.4 to 2.3 times too strong (lane the same).

## 6. Raw shear

Sound. The largest doubt is the amplitude: left free, the excess falls from +376 / +417 to +80 / +86, but at sigma8 0.45 / 0.43, which this theory cannot have (0.81). All softenings together, canonical: half the extra pull, large scales only, amplitude free: still +41.7 (line 9); a quarter of the extra +20.8; a tenth +6.3. Error 2 makes the lane's excess too small, not too large.

## 7. Card

- G4, G5, G6, G7 carried, G1, G9 run: agreed. G5 can read RUN (the lattice shows one potential). G6's program already reads ordinary matter's pull.
- G3 keeps PASS but needs the tag FRAGILE, on both footings, with the disc's mass named.
- G0b: the gate's title is "one covariant, local action". The filter is not local in space. The card line should say so; I do not judge the word.
- Count with my words, before the other reviewer's word on G8: canonical 8 PASS / 5 FAILS / 4 NOT DECIDED, alt 8 / 6 / 3.

## 8. Not checked

- The lane's Boltzmann code was not repaired and rerun; my own code did that step.
- The web's ratio is held fixed during the refit, as in the lane.
- Real gas physics; only the crude smearing above. Softened shear for alt.
- G2's estimator, Saturn and Q2 were read, not recomputed. Clusters, cluster shear and lensing rows: by hand only.
- `b_lens1.out` was changed once after the blind time stamp: a folder path was cut from a warning line.
