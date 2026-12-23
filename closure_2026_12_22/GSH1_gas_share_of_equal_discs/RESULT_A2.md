# GSH1 ADDENDUM A2, RESULT: the law's miss sits at the EDGE of gas-rich discs, not inside them. REPEATS on fresh galaxies, both footings, same word blind; FRAGILE once an error the rules forgot is counted

INFORMATION ONLY: adopts nothing, moves no gate word, changes no frozen word of GSH1. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. What is tested is the law acting on ordinary matter ALONE. Rules: ADDENDUM_A2.md (commit c75ae86f70, before the run).

## Words

| | canonical | alt |
|---|---|---|
| **word** | **REPEATS** (all of e1 to e8 too) | **REPEATS** (all of e1 to e8 too) |
| the law, edge minus inside | -0.072 +- 0.021 (-3.5): BREAKS | -0.070 +- 0.022 (-3.1): BREAKS |
| second program, blind, 162 galaxies | REPEATS, -0.069 +- 0.022 (-3.1) | REPEATS, -0.067 +- 0.022 (-3.0) |
| with star-mass errors of single galaxies taken out | -0.056 (-2.7): STRAINED | -0.054 (-2.5): STRAINED |
| the same, blind | -0.053 (-2.4), word then FRAGILE (e3) | -0.051 (-2.3), FRAGILE (e3) |

164 fresh galaxies (132 Apertif, 32 WALLABY). Dex of speed per factor ten in gas over stars, at one ordinary mass. SPARC, where the idea came from: -0.050 +- 0.014.

| model (canonical) | fresh | SPARC |
|---|---|---|
| law on ordinary matter | -0.072 +- 0.021 | -0.050 +- 0.014 |
| halos tied to ordinary mass (count) | -0.052 +- 0.023 | -0.026 +- 0.011 |
| Moster (star mass) | -0.006 +- 0.021 | +0.006 +- 0.013 |
| lensing (star mass) | -0.007 +- 0.021 | +0.006 +- 0.012 |

The blind reader's made-up samples, judged by the law: -0.016 if the law is true, -0.045 if halos go with all ordinary matter, -0.066 if they go with stars. Seen: -0.069.

## What this settles

**Line widths, tilts and distances did not make GSH1's trend.** No width enters here; a tilt error moves edge and inside alike.

**Heavier stars in gas-poor discs do not mend it.** They bring the edge right and the inside wrong: on SPARC, the 0.2 to 0.3 that heals the edge takes edge minus inside from -0.05 to -0.10 (`gsh1_radii.out`).

**The formula is not to blame.** With the law's field equation solved in each disc the fresh slope grows, from -0.072 to -0.092 (`gsh1_edge_after_field.out`; with a0 off it equals the formula, and two ways to write the equation agree to 0.0015). No other point-by-point law does it either: a free curve fitted to these very galaxies leaves the edge at -0.051 +- 0.010 and edge minus inside at -0.041 +- 0.011 (fresh and SPARC, `gsh1_edge_after_shape.out`).

## What it does not settle

1. **Disc size.** Gas-rich discs are larger at the same mass. With disc length in the fit, the fresh edge minus inside falls to -0.030 +- 0.017, and with star-mass errors taken out to -0.01 (formula) or -0.02 (field equation) +- 0.017. SPARC, with its own photometry, keeps -0.044 +- 0.016. For the law neither size nor gas share should matter, so a trend with size is a miss too, unless the atlas's sizes are off. A second size, from the 26 mag isophote, gives -0.053 +- 0.016 in place of -0.072. On the 8,504 discs with line widths lane OGW1 finds the same: the half-mass radius takes half of the gas-share miss, -0.063 to -0.030, no measure of packing takes all. This is the most serious open point.
2. **Star-mass errors of single galaxies** (found by the blind reader): they fake -0.016. The rules counted only shifts shared by all. This is why the word is called FRAGILE here.
3. **Distance:** with it in the fit the blind slope is -0.052 +- 0.017; cause unknown.
4. **WALLABY alone** gives +0.02 +- 0.07: no information. The fresh result is Apertif's.
5. "Inside" is a single ring in half the fresh galaxies.

**The edge alone** needs no star sizes: -0.047 +- 0.018 fresh, -0.055 +- 0.012 SPARC, -0.069 and -0.063 with star-mass errors taken out. At equal size: -0.043 +- 0.019 and -0.045 +- 0.014. It is what star masses could mend. Halos tied to star mass miss there a little as well once star-mass errors are taken out (-0.039 +- 0.019 and -0.027 +- 0.014).

## Could an outside pull make it? No (`gsh1_outside.out`, after the fact)

No disc lane had counted the outside pull (external field) of the law's own action. Form B's adopted rules have none; its static equation has. It slows a disc at the edge and spares the inside, which is what is seen, and gas-rich discs have the weaker pull of their own at the edge (-0.59 dex per factor ten). So it was put in, the same for every disc, e = Newtonian outside pull over a0.

| | canonical | alt |
|---|---|---|
| e that takes the gas-share miss of the 8,523 discs away | 0.06 to 0.08 (an actual pull of 0.3 a0); it takes the level miss away too | the same |
| e the edges of 283 measured curves allow, 2 errors | up to 0.020 | up to 0.032 |
| fit of those edges against the plain law, -2 ln L: outside pull / gas share, level fixed | -4 / -19 | -27 / -18 |
| the same with a free level | -1 / -19 | -1 / -21 |
| what surroundings supply (SPARC galaxies in Chae et al. 2021, the larger reading) | about 0.006 | the same |

At e = 0.06 the edges of the measured curves would turn 6 to 8 per cent faster than forecast (canonical). An actual pull of 0.3 a0 needs a neighbour like the Milky Way within about 40 kpc of every disc. On alt a weaker outside pull (0.025) helps the level, not the gas share. **So the outside pull is not the way out.** Limits: one strength for all discs; the law's function with the pulls added in quadrature (the mean over directions gives the same within 0.015).

## All corrections together (`gsh1_edge_all.out`, chance errors only, canonical)

| fresh galaxies | edge | inside | edge minus inside |
|---|---|---|---|
| as graded | -0.047 | +0.025 | -0.072 +- 0.018 |
| star-mass errors out | -0.069 | -0.014 | -0.056 +- 0.018 |
| and the field equation | -0.070 | +0.001 | -0.071 +- 0.019 |
| the same with isophote sizes | -0.070 | -0.014 | -0.050 +- 0.017 |

## Attacks that failed

Smearing by the beam (none corrected at all: +0.009, wrong sign; without the first ring -0.056), bulges (-0.066), warped discs left out (-0.069), how far the curve reaches (-0.089 with it in the fit), any single galaxy (-0.079 to -0.069).

## Bottom line

GSH1 stands, and its cause lies inside single galaxies: about 2.5 to 3.5 errors on fresh data, SPARC the same way. Not a proof: star masses, star sizes and disc size are not separated well enough.
