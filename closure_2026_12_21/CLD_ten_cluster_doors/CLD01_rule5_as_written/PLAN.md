# CLD01 plan: rule 5 as written (every choice FROZEN_CRITERIA.md left open), written before any graded number

Lane text, tests and words: `../FROZEN_CRITERIA.md`, CLD01. Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* FITTED; footings side by side.
**Not blind.** Known to me now: all 17 rows of JCF1 (lowest score -0.9), CFF1's share per sample (six pointed samples 0.90 to 0.98), ESH1's HSC shape (+0.018, passes), RB1's hydrostatic ladder. Timing runs only so far.

## The two readings
- "holds" (the cluster path): cold share = 5.2715 (native of 5.41) x baryons held, inside the record's fair-share radius. "fell in" (rule 5's text): the same x lambda, lambda = baryons that fell in / baryons held, lambda >= 1, unknown.
- Layout of the extra share: primary = CFF1's layout 2 (the record's cold function for lambda times the baryons; baryon term stays what is there). Printed = layout 1 (same shape, scaled).

## T1 floor (rows and covariance: JCF1's own functions rows / terms / evaluate, unchanged; 2 footings x 2 h)
- T1a: no row below -2 with every error. T1b: D2 = min over mu >= 0 of (r - mu)' C^-1 (r - mu); p = share of 20,000 draws from N(0, C) with a larger D2 (mu = 0 is the least favourable case). Two readings, both must have p >= 0.05: 17 rows each free upward; 9 samples (JCF1's list) each with one free upward shift.
- Sweeps that make it [FRAGILE] if the word changes: KiDS right, HSC right, shear scales 0.030, stars 0.20, input errors halved, record's gas beyond R500. Printed: no input errors at all.
- Power: true cold share 25 % below the rule's (rows -0.102 dex), share of 4,000 mocks with p < 0.05. Under 0.5: NO POWER; under 0.8: [LOW POWER].
- Mutation: pointed rows moved by -0.10 dex must break the floor in all four cells.
- T1c, printed, changes no word: per object, z = (M_lens - M_B) / sigma, with the paper's lensing error, the gas error and 0.08 dex of projection scatter (sweeps 0.05, 0.11), M_B from CFF1's per-cluster tables at lambda = 1: LoCuSS, CCCP, CLASH, XXL, SPT. S = sum of min(z, 0)^2 against all-at-the-floor draws, and the count below -2. X-COP: RB1's stored f_ret is quoted.
- Also printed: the largest loss the pointed rows allow at 95 %.

## T2 shape
- Cluster bins: KiDS-Legacy (LSC1's calibrated amplitudes, boost on the data, patch leakage; never the per-tile one) in three thirds of catalogue gas mass; HSC in ESH1's three redshift bins. One lambda >= 1 per bin. Gas G0, stars S1, reduced shear, distances converted as in ESH1.
- Ranges: (i) 0.46 to 3 Mpc, (ii) every bin from 0.15 (KiDS) and 0.20 (HSC) Mpc. Chi-square summed over the three bins, degrees of freedom = points - 3. HOLDS only if p >= 0.05 for both surveys, both ranges, both h, in layout 2. If only range (ii) fails: SHAPE BROKEN [INNER ONLY] (miscentring is not modelled).
- Errors: KiDS = resampling whole clusters within the third (3,000 draws, Hartlap factor); it holds shape noise, chance structure along the line of sight and cluster-to-cluster scatter; it lacks sources shared by neighbouring clusters. HSC = the paper's error bars read off its figure, taken as independent; they lack structure along the line of sight and every correlation between radii.
- Sweeps [FRAGILE]: KiDS shape noise only; KiDS boost in the weights; KiDS temperature thirds; HSC plus a chance-structure term (shear 0.003 per cluster, correlation exp(-|d ln R| / 0.7)).
- Printed: layout 1; lambda from 0.46-1.42 against 1.42-3 Mpc and their difference; lambda allowed below 1.
- Power: a cold layout stretched or shrunk by a factor 2 at free lambda must raise the expected chi-square by >= 4, in range (i), else that survey has NO POWER. The best stretch and its error are printed.
- Mutation: data beyond 1.42 Mpc x 0.6 must give p < 0.05 in both surveys. Plant: 400 mocks at lambda 1.5, p < 0.05 in 5 +- 3 %.

## T3 (printed)
- Retained fraction 1 / lambda per row (layout 2) with lensing error and with every error, against hydrostatic f_ret of the GS4 list with KVM18 stars at the same baryon mass (running median, bootstrap error).
- Patch: 59.5 / 5.41 = 11 times is the most a patch can give (PD1). Energy: (lambda - 1) M_b x [phi(r_out) - mean phi of the gas inside R500], NFW potential of the total mass, r_out = 2 R500 (just outside) and the turnaround radius; supply 0.1 x M_BH c^2 with M_BH = 0.004 M_star (0.002 to 0.005). Printed as the coupling needed.
- Printed, graded by CLD02 and not here: JCF1's chi-square with the hydrostatic loss put in.

## T4
Same baryons fallen in, same clusters: rule 5 as written against standard cosmology (NFW with Diemer 2019 concentration, neighbours' term), in dex per radial bin, against the data errors. If the two agree inside them: "nothing new on clusters".

## Standard cosmology, same rule
Floor: M500 = M_b(<R500) / 0.157 (nothing lost; JCF1's 0.90 removed with its own response per dex of baryons). T1 on JCF1's rival rows (own distances primary), T2 with a free mass >= that floor, T3 on the same rows.

## Checks
KA1 JCF1's 22.30 / 20.42 and 28.15 / 26.10 (0.01). KA2 my KiDS profiles at lambda = 1 against LSC1's graded cells, seven JCF1 keys, both h (0.02 dex). KA3 my HSC stacks against CFF1's stored tables, both layouts, lambda 1, 1.5, 2 (0.002 dex). KA4 RB1's five ladder medians (0.03).
Second routes: T1 by a bounded minimiser and the chi-bar-square mixture formula; T2 for HSC from CFF1's stored tables, for KiDS from the two-band difference.

## Words
FLOOR BROKEN (T1a or T1b fails in any cell) / SHAPE BROKEN (T2 fails) / NO POWER (T1 power < 0.5, or both surveys without power in T2) / else RULE HOLDS, AMOUNT NOT PREDICTED. Hand estimate: D2 about 2 to 3 and p about 0.8; HSC lambda 1.4 to 1.7 with p about 0.3; KiDS heavy 1.2, p 0.1 to 0.5.
