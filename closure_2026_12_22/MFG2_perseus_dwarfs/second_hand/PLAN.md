# MFG2, second hand: plan

Written before any prediction is set beside a radius. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical and alt (a0 = 9.3603e-11 and 1.1312e-10 m/s^2) are never pooled.

**What I have read.** FROZEN_CRITERIA.md, mfg2_queries.sh, the blind sample, MFG1 and SSC1 with their live runs. Of the opened radii I saw one row by chance while looking at the file's layout (EDwC-0023, ratio about 0.4). I have not opened the main lane's result, its outputs or its programs for the comparison.

## Method

1. **Data.** Read how the papers measured R_GC. Ask VizieR for the same columns again and compare the 59 rows with `mfg2_data.json`.
2. **Orbits.** Own program in C: radius, radial speed and spin of each cluster in the galaxy's pull, step set by the orbit, 10 billion years. Not MFG1's code.
   Friction is Chandrasekhar's local formula with the stars' (and in H the halo's) own density and speed at the cluster's place. The wake is summed over distances b from the cluster,
   from the larger of G m / v^2 and 5 pc out to the cluster's own radius. In L and E each distance counts nu^2 times, nu taken at the pull of the galaxy (E: and of Perseus) and the cluster together.
   One factor per world, and one inner radius below which friction weakens, set on MFG1's live runs (halving time within about 25 per cent). E takes L's settings. No pull between clusters.
3. **Outside pull for E.** Perseus: 6.65e14 Msun inside 1.79 Mpc, concentration 5; distance in space 1.2 times the distance on the sky.
4. **Clusters.** Masses above the turnover of the brightness counts, log-normal, half a normal curve 1 magnitude wide, mass to light ratio 2. Eccentric orbits: isotropic start speeds. Starts: exponential on the sky, half-number radius s R_e.
   Clusters that end at r = 0 stay in the prediction. The prediction is turned into a radius the way the paper did it; the plain half-number radius on the sky is the check.
5. **Start rule**, the same for every world, own best values for each: ln s = a + p ln(R_e / 1.9 kpc) + q ln(M / 3e8 Msun), plus a scatter t from galaxy to galaxy. s is kept between 0.3 and 10. Check: the same with a quadratic term in ln M, because a bend in the starts can imitate sinking.
6. **Comparison.** Each y = ln(R_GC / R_e) with its published error and 0.15 for the galaxy's own size; the scatter of the starts is carried through the orbits (so it is wider where clusters sink). D(A over B) = -2 ln L of B minus that of A, each at its best.

## Lines for the words, per footing

- World: 500 made-up samples from its own best fit, fitted again. Share with a worse -2 ln L: 0.05 or more HOLDS, 0.0027 to 0.05 STRAINED, below FAILS. If the usual start has to lie above 4 R_e for light galaxies: NEEDS FAR STARTS.
- Pair: |D| of 6 or more and the same sign in 95 per cent of 1,000 redraws of galaxies: PREFERRED. |D| of 6 or more only: LEANS. Else CANNOT TELL.
- FRAGILE: the word changes with the quadratic start rule, ages of 8 billion years, stellar masses twice or half, friction times 0.67 or 1.5, without the three galaxies that weigh most, a Student curve instead of a normal one, or the other reading of R_GC.
- LOW POWER: in made-up samples the true world wins by 6 or more in less than half of the cases, whichever of the two is true. Printed before the real answer.

## What would change my mind

- For L or E: a lead that stays without the three heaviest-weighing galaxies and with a bend allowed in the start rule. A lead that lives on the start rule alone is no evidence for the law.
- Against L or E: light, large galaxies with cluster systems as wide as their stars or wider, while the starts would have to lie beyond 4 R_e.
- Against using the data at all: R_GC limited by the search window, by a prior or by the first guess of the fit; or a choice of galaxies that removes the ones with sunken clusters.
- Not excluded by any number here: stars that spread after gas loss, tides of the cluster, nuclei counted as clusters. I will say in which direction each pushes.
