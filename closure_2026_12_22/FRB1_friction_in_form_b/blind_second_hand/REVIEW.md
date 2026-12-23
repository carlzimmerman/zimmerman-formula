**CONFIRMED WITH CORRECTIONS**

# Review of FRB1 (result c55df06a38) by the blind second hand

2026-12-22. My own result was committed first (7872f1fc37, `BLIND_RESULT.md`); only then did I open the lane's result, departures and programs. The extra checks here (`sh_stage2.py`, `sh_stage2_*.out`) were made after that, so they are not blind. Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

## In short

1. **"The rules do not define the friction": holds.** The page should quote the two sentences of PAPER72 that lean opposite ways.
2. **"The extra pull does not follow a moving cluster": holds.** The quoted number, -0.1 to 0, is too narrow. It should read **about -0.25 to 0**, and -0.15 to -1.2 for the widest wave. The reason is a fault in one average, not in the physics.
3. **"The action gives the law or the right fall, not both": too strong.** Between about 2.3 and 3.5 per Mpc both are strained, neither is ruled out. The record's own word there is CANNOT TELL. "No lane fails an ordinary cold halo" holds for the lanes in the table, but they did not all test the same halo.

No graded word of FRB1 changes.

## Number by number

A = SSC1's galaxy, C = 1e7 Msun and 0.7 kpc, D8 = 1e8 Msun and 1.2 kpc. Radii 0.5 / 1 / 2 R_e, canonical. "Charge" is the charge's part only, over world H's friction.

| quantity | FRB1 | mine | agree? |
|---|---|---|---|
| swing of the charge over orbit rate, A | 0.54 / 0.54 / 0.42 (mean over directions) | 0.49 to 0.71 / 0.48 to 0.70 / 0.37 to 0.54 | yes |
| the same, C | 0.50 / 0.47 / 0.37 | 0.45 to 0.65 / 0.42 to 0.61 / 0.32 to 0.47 | yes |
| in-step answer, circle, A | -0.07 / -0.03 / -0.02 | -0.10 / -0.09 / -0.05 | same sense, factor 1.4 to 3 (correction 1) |
| widest wave, stars held, A, 1 R_e | -0.437 (their modes, my reading) | -0.438 | yes |
| straight line, charge, A, 1e6 | 6.6 / 2.9 / 1.9 | 9.3 / 3.7 / 2.2 | yes; I use the density at the point, they the mean round it |
| exact circle, first order, after the switch-on, A | 0.08 / 0.05 / 0.00 | 0.07 / 0.05 / 0.06 | yes: almost none |
| far point 3 times the near one, A, 1e6 | 4.2 / 2.4 / 1.5 | 4.0 / 2.6 / 2.1 | yes, within 40 per cent |
| the same, C, 1e6 | 2.3 / 1.9 / 1.3 | 3.8 / 2.2 / 1.8 | factor 1.1 to 1.7 (their inner cut is wider for this cluster) |
| nearly round, A, 1.9 kpc: far over near 1.1, 1.25, 1.5 | 0.70, 0.88, 1.28 (alt 0.28, 0.68, 1.28) | 0.57, 1.05, 1.57 (alt 0.34, 0.82, 1.48) | yes |
| circle beyond first order, cluster blurred over 20 / 50 pc | 0.81 / 0.39 | 0.92 / 0.41, own program | yes |
| friction time of H, A, 1.9 kpc, 1e6 | 6.5 billion years | 7.9 | yes |

Alt gives the same picture. The stars' own wake I did not check.

## Claim 1: the rules do not define the friction. HOLDS

- The three readings differ in all 18 cells by construction (they are worlds L, S and H). The claim rests on the text, not on the numbers.
- **To add.** The page says rules 2 and 3 lean to "moves as a mass". PAPER72 says more, both ways:
  - Rule 4 there: "The halo is the charge itself and gravitates and lenses as mass." That leans to H.
  - On dwarfs inside a host: "In form B a dwarf keeps the phantom of its own baryons inside a host, cut only by tides." For the body's own halo that is "at once", so it leans to L.
- RFX1 (12 November) already noted that the inertia and momentum of the halo are never stated. That should be cited; the finding is not new.

## Claim 2: the extra pull does not follow. HOLDS, numbers corrected

**Correction 1.** The lane's "keeping up" for whole orbits divides by a static answer that includes the free shift of the whole galaxy (l = 1). That shift costs nothing, so its static answer has no finite value; the program puts in a floor of its own (1e-3 of the median). This makes the divisor too large and the ratio too small. With the lane's own modes (`sh_stage2_keep.out`), canonical, over all nine places:

| what is counted | in-step answer |
|---|---|
| as the lane counts (its cells: -0.114 to +0.002 over all orbits) | -0.10 to -0.01 |
| widest wave left out | -0.16 to -0.03 |
| stars held, all waves | -0.25 to -0.04 |
| stars held, widest wave alone | -1.2 to -0.17 |

The words hang on lines at 0.25 and 0.75 from above, so none changes. "An in-step answer between -0.1 and 0" should read "between about -0.25 and 0 in sum; out of step, down to -1.2, in the widest wave".

**Correction 2, scope.** The title says the action "never" gives the law's friction. Only faint galaxies (x 0.07 to 0.2) were computed. I tried brighter ones with my shells (`sh_stage2_dense.out`, x 0.4 to 7): the sum stays between -0.28 and +0.12, so the law's friction does not come back there either. But the widest wave does keep up in bright, dense galaxies (0.7 to 1.4 of the static answer). Say "in faint galaxies", and that slow, wide disturbances in bright galaxies are another matter.

## Claim 3, against the sources

| quoted lane | right? | what to change |
|---|---|---|
| SSC1, worlds L, H, S | yes | none |
| SSC1, soft clock "inside the range that holds", 10 to 37 times S | **right, but not from SSC1's rows** | SSC1's highest row is 12 times S. I ran its own programs further (canonical, after the fact): times 12, 20, 37 give p 0.95, 0.98, 1.00, so it holds. The price grows: a nucleus above 3e6 Msun in 4, 25 and 89 per cent of runs (SSC1's mark is 95). Say "extended by the second hand" |
| SYN22 | yes | its 28 km/s is for textbook halos (1e12 and 1.5e11 Msun) put in by hand, not for the law's own halo |
| MGP1, WGH1 | yes | margin at 2 per Mpc is thin, as WGH1 says; the bound is for a clock soft since redshift 0.5 |
| CLF4 | **out of date** | since its second correction (beeeb78f1e, 19:07, after FRB1's page) mu_K 2 is STRAINED too, on both footings; only 3.5 is ALLOWED |
| MBF | yes, limits missing | STRIPPED is the word for a straight plunge; for circular orbits the frozen word is NOT EVALUABLE, though every finished run strips; at 1e9 per Mpc NOT EVALUABLE |
| LGF1 | nearly | "cannot tell" is its word, but a clock that was always soft is strained there |
| OPR5 | **not quoted, and it matters** | see correction 3 |

**Correction 3.** "Where its action makes the law the halo falls too slowly" is true up to 2 per Mpc (WGH1). OPR5 A1 leaves 2.28 to 3.52 (canonical) and 2.58 to 3.35 (alt) for a clock that was stiff early and went soft later: strained by the pairs and by lensing, not ruled out, word CANNOT TELL. OPR6 (6e660b9b10) did not close it. One constant value is EMPTY. So: "no constant stiffness gives both; for a clock that changed with time, both are strained and neither is ruled out".

**Correction 4.** "One behaviour that no lane fails" joins three different halos: the law's own halo that can move (SSC1), textbook halos (SYN22's control), and halos of a simulated universe (MGP1, WGH1). Each passed its own test; no single halo was put through all of them.
SYN23 (4441f01d6d, 20:05, after FRB1's page) now narrows this gap: form B's own halos, free to bend and lag, give the Milky Way's drift, 27.6 / 26.4 km/s against 32 +- 4, MATCHES on both footings. The same halos as stiff balls FAIL on both [FRAGILE]. The table should take both in: the first supports the "ordinary cold halo" row, the second turns "not graded" in the "stays fixed" row into a fail. The pairs are still open for form B's own halo.

What stays: such a pass is no evidence for form B, and the page says so. The page also says rightly that small bodies without a halo get no extra pull from an ordinary halo and that this was not graded.

## Smaller points

- Weak point 7 ("no blind second program") can now point here.
- The graded word MIXTURE rests on the exact circle, a special case. The page says so. My shells agree that the circle is special.
- Both programs start the charge at rest and hold it to its place with one spring; neither solves the full equation once streams cross. This is still the largest open point.
- All seven planted errors are caught (six by a failed check, one by changed words). I read these outputs and did not run them again.
