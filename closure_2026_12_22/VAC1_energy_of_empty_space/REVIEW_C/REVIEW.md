# Review C: GAP **UPHELD WITH CORRECTIONS**, CSL **UPHELD WITH CORRECTIONS**. No door to kappa reopened on canonical; one weak landing on alt

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* stay FITTED. Plan: `PLAN.md`. Programs: `revc_gap.py`, `revc_csl.py`; each control exits 1. Lean files read, not recompiled.

## GAP

**What I confirm.** My own derivation (real law, clock stiffness kept) gives GAP's two static equations once mu_K = 0. A second solver with an equation of state and ordinary pressure reaches the balance radius in 42 of 42 cases (neutron star, galaxy, cluster; kappa 0.01 to 1000) and in 40 of 40 for bodies up to 0.05 of the largest mass (kappa up to 1e4). NO SELECTION stands.

**Corrections, by weight.**
1. **"In the adopted action" is too much.** That action has one constant mu_K, not zero; it adds r^2 mu_K^2 (Q-1)^2 and r^2 mu_K^2 (1-Q^2) for a clock at rest. GAP switches it off there by hand. BHS1 (row 4d) calls the join open for that reason. Say: "in the adopted action with mu_K set to zero where the clock is held".
2. **"For every kappa and every mass a solution exists" is about SOME body.** Lean `no_selection` proves one metric value for each lapse slope, at each radius separately. It contains no second equation and no density. For given bodies the evidence is numerical: GAP's 64 cases and my 82. No proof exists. At mass 0.1 GAP's own rows include orbits above light speed (kappa 10, alt: v^2 = 2.1) and cases with no solution (kappa 100).
3. **The place of the join is free, not fixed.** The equations allow the join: lapse, metric and momentum match with no shell. With S the clock's speed squared, S = S' = 0 at any radius and S'' = -2 x y (x+2) V'/r^2, V the law's extra mass (GAP only tested this). So a clock can let go wherever V does not rise, anywhere from r_pk to r_0. The rule that picks r_pk leans on HLT1, but HLT1's word there is HEALTHY (bounded growth). Drop "Both demands together fix r_j" and "removes the free constant". That the clock is held at all is an assumption.
4. **"Nothing can break" is too strong.** One coefficient never vanishes while F > 0; F can reach zero.

**The scaling argument.** It is exact for slow motion and weak fields. I extend it: it also holds for fields that change and are not round, with the same densities at the same times (checked). It needs: no c, no mu_K, no L*, no fixed length or mass in the matter (gas physics, size of the ripples), and a condition meant for ALL masses. If mu_K slides to mu_K/t and L* to t L*, it survives; so those two can only trade kappa for themselves.

**Where relativity breaks it.** The measure is a0 R/c^2 at kappa 1/2: neutron star 1e-23, black hole of 1e10 Msun 3e-14, largest clusters 6.5e-5, the horizon 0.14. Only something of horizon size could select.

**Repairs tried.**
- *The horizon singularity as a condition.* The law's stress grows as a0^2 ln(1/n), the mu_K term as 1/n^2, so they cannot cancel. No singularity means a0 = 0.
- *A threshold for given bodies.* None found up to kappa 1e4. (Thresholds in my first run were a solver fault.)

**Still open:** changing fields of horizon size at full strength, and mu_K > 0 with a clock at rest.

## CSL

**What I confirm.** S6 by my own integrator agrees to 1e-4; so does the DESI value for a constant vacuum (36.1). NO SELECTION stands.

**Corrections, by weight.**
1. **`no_link` is nearly empty.** It splits one total B + C in another way and then DEFINES a0 with a free k. No source enters, so it cannot carry the headline. Say: "the smooth expansion does not link them, nor do the seven sources tried".
2. **"The cold amount is a starting value" is not needed, and not always true.** Freeze-out, a shared asymmetry or a topological charge could fix 5.41. Kappa stays free, because a0 is not in those events. The premise that works is "a0 is absent early". For sources running at the rate a0/c this can be shown: on canonical (kappa 1/2) the rate times the age at z = 1100 is 3.7e-6. All light and neutrinos turned into cold matter that way give 3e-6 of what is needed. On alt the rate is 0.17 H always, and the amount again depends on the start.
3. **S6 on canonical is weaker than written.** The feed goes as the square root of the vacuum, so from exactly zero it may stay zero or leave at any moment. Any seed, however small, starts it at once; from the microwave background kappa is then below 5e-4. So S6 needs a switch, not only a date.

**Physical events as the start of S6** (named in the plan first; the 1e8 row was not blind; a sixth, z = 150, gives about 0):

| event | z | canonical | alt |
|---|---|---|---|
| middle of reionisation | 7.67 +- 0.73 | 0.72 (0.62 to 0.84), +4.9 errors | 0.037 |
| its end | 5.5 | 1.21 | 0.093 |
| typical clump 1e8 Msun | 3.39 | 2.75 | **0.358, -0.4 errors** |
| typical clump 1e6 Msun | 5.09 | 1.38 | 0.115 |
| ripples' rms pull = a0 | 21 | 0.155 | 0.002 |

- Canonical: no event works. Reionisation is nearest; counting the error of its date too, it is about 2 errors off.
- Alt: one landing in 12, no surprise. "Typical" and 1e8 Msun are choices; the route's fair DESI test is worse there by about 10; nothing explains a start everywhere at once. The word stays TRADE.

## For the lane's closing statement
"No round static galaxy tried selects kappa, and no rule for all masses can in slow, weak fields without the stiffness terms" is safe. "The full nonlinear theory allows every kappa" is not shown.
**Numbers of kappa tried here: 12.** The table is from the second run; the first had a wrong growth function.
