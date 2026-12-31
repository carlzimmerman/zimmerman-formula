# CRR1, frozen page: do galaxy clusters share one acceleration relation, and is there one trend that holds for clusters and single galaxies alike?

Written and committed on 31 December 2026, alone, before any cluster's acceleration scale was worked out. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10) enter only where a cluster is set against the law of galaxies; they are never pooled. Cold dark energy, never a particle.

## Why

In single galaxies the pull seen, g_obs, follows the pull of the ordinary matter, g_bar, along one curve with one scale a0 (the law). The record has set clusters against our rules many times (CLR1 on 106 HIFLUGCS clusters, RB1 and XCV1 on X-COP, CCC1, GIC1 to LTF1 in our own runs), but never put every cluster on one acceleration relation, compared the clusters with each other by what they are, and asked whether one trend joins them to single galaxies.

## What is measured

For every cluster and every SPARC galaxy, **A**: the scale that the law's own curve, g_obs = g_bar nu(g_bar / A), nu(y) = 1/2 + sqrt(1/4 + 1/y), needs to fit that body alone (least squares in log g_obs, A free, nothing else free). A does not depend on the footing; a galaxy that keeps the law has A = a0.

## Samples (each graded on its own, never pooled)

- **X-COP**, 12 clusters (Ettori and others 2019; files on disk): total mass from hot gas in balance (the non-parametric forward fit, M_FORW, and its error), gas mass, star mass (smoothed). Ten radii evenly in log from 0.1 to 1.0 R500 where all three are defined. g_obs = G M / r^2, g_bar = G (gas + stars) / r^2. Characteristics: M500, z (Ettori and others 2019), gas fraction at R500 (from the files).
- **CLASH**, 20 clusters (Tian and others 2020, table of their figure 2, on disk): total pull from lensing, ordinary pull from gas and the central galaxy, 3 to 6 radii each, 14 to 600 kpc, with their errors. Characteristics from the table itself: total and ordinary mass within its largest radius.
- **HIFLUGCS**, 106 clusters (Chen and others 2007, as CLR1 transcribed them): single beta model of the gas and its temperature Th, isothermal balance, mu = 0.6, mu_e = 1.17, converted from h = 0.5 to h = 0.7. Eight radii from 0.2 to 1.0 R500. Gas only (no stars in the source); a row adds stars as 0.15 of the gas mass. Characteristics: Th, M500, z, gas fraction at R500, cool core (cooling time at the centre 1 Gyr or less, Chen's table).
- **SPARC galaxies** (Lelli and others 2016), quality 1 or 2, tilt 30 degrees or more: g_obs = V^2 / r, g_bar from gas, disc (mass-to-light 0.5) and bulge (0.7). Characteristics: ordinary mass (0.5 L[3.6] + 1.33 M_HI), V_flat.

**Error of each A:** the fit's own, added to what a common shift of all its g_obs by one listed error does (X-COP: M_FORW +- its error; CLASH: the mean listed error of log g_tot; HIFLUGCS: Th +- its 90 per cent error divided by 1.645; SPARC: the fit's own, with a floor of 0.02 dex on each point).

## Questions and lines

**Q1. One relation among clusters?** The spread of log A between clusters of one sample beyond their errors, tau, by maximum likelihood, with a 95 per cent interval from the likelihood profile.
- ONE RELATION: upper end of tau 0.20 dex or less. NOT ONE: lower end above 0.20 dex. CANNOT TELL otherwise.
- Q1b, the shape: with each cluster's own A, the slope of what is left against log g_bar inside clusters (each cluster centred). THE SHAPE HOLDS if |slope| < 0.10 or within 3 errors of 0; THE SHAPE FAILS if |slope| > 0.10 and more than 3 errors from 0.

**Q2. The same scale as galaxies?** The middle log A of the clusters of one sample against log a0 (canonical -10.029, alt -9.946); error 1.25 times the spread over the square root of the number of clusters.
- SAME: within 0.10 dex. DIFFERENT: more than 0.30 dex and more than 3 errors away. CANNOT TELL otherwise. SPARC's middle log A is read the same way (a known answer, K5).

**Q3. Does A follow what a cluster is?** Robust straight line of log A against each characteristic listed above, one at a time; for the cool core the difference of the middles of cool-core and other clusters. A TREND if more than 3 errors from 0, NO TREND otherwise. Ten tests in all (HIFLUGCS 5, X-COP 3, CLASH 2), so about 0.03 false alarms are expected by chance.

**Q4. One trend for clusters and galaxies?** For X = log ordinary mass of the whole body (within R500 for clusters, within 600 kpc for CLASH) and X = log of its typical speed (sqrt(G M500 / R500) for clusters, V_flat for galaxies):
1. The line of log A against X fitted to one sample's clusters alone, carried to the middle X of the galaxies, against the galaxies' middle log A.
2. The slope that joins the two, b_join = (middle log A of clusters less that of galaxies) / (middle X of clusters less that of galaxies), against the slope the galaxies show among themselves, b_gal.
- ONE TREND IN X: (1) within 0.15 dex and (2) b_gal within 3 errors of b_join.
- NO ONE TREND IN X: b_gal more than 3 errors from b_join, or (1) more than 0.15 dex and more than 3 errors off.
- CANNOT TELL otherwise (for example when carrying the clusters' line that far down is too uncertain).

**FRAGILE** if a row changes a word: X-COP with the NFW fit in place of M_FORW; radii from 0.2 R500 only; HIFLUGCS with stars as 0.15 of the gas; HIFLUGCS from 0.1 R500; CLASH without its innermost radius; SPARC with mass-to-light 0.4 and 0.6 for the disc.

## Known answers, checked first (no acceleration of a cluster opened)

- **K1:** a made-up cluster (beta-model gas, the law's curve with A = 2e-9, X-COP's radii) gives back A within 0.02 dex; the same with A = 1e-10.
- **K2:** a made-up exponential disc with A = 1.2e-10 gives back A within 0.02 dex.
- **K3:** 30 made-up clusters with log A errors of 0.1 dex: with tau = 0 the upper end of tau is 0.20 or less; with tau = 0.4 the lower end is above 0.20.
- **K4 (units):** X-COP's total mass read at R500 agrees with Ettori and others' M500 to 10 per cent in the middle; HIFLUGCS's isothermal mass at R500, as rebuilt, agrees with Chen's M500 to 20 per cent in the middle. These read one mass per cluster, not the relation.
- **K5:** SPARC's middle log A lies within 0.10 dex of -9.95 (the galaxies' known scale with these masses of stars, about 1.1e-10).
If K1, K2, K3 or K4 fails, the sample it touches is NOT EVALUABLE.

## Sabotage

**M1:** in HIFLUGCS, every g_obs is raised by 0.25 (log10 M500 - 14.5) dex, which in the deep regime asks for A rising as M500^0.5. The Q3 slope of log A against log M500 must rise by 0.35 or more (0.5 expected). If not, Q3 does not count.

## What this page cannot say

- Masses from hot gas in balance can be 10 to 30 per cent low; lensing (CLASH) has its own biases. Each sample is graded alone for that reason.
- HIFLUGCS's isothermal beta model is rough, and it has no stars.
- A is what the law's curve with a free scale needs. It is not a test of form B's own cluster rules (the retained cold, 5.41 times the visible mass); CLR1 did that.
- A trend in Q3 or Q4 is a correlation, not a mechanism. ONE TREND would be a clue for the theory to explain, not a result for it.
- Clusters are measured at 0.1 to 1 R500 and galaxies within their discs; "everywhere" here means these two kinds of body only. Groups are not in it.

## Not blind

I know that clusters lie above the law of galaxies: the record's law alone leaves +0.11 to +0.24 dex at R500 on HIFLUGCS (CLR1), and Tian and others reported that CLASH clusters follow a relation of their own with a scale near 2e-9 m/s^2, as I remember it. So Q2's DIFFERENT is expected. Q1, Q1b, Q3 and Q4 are not known to me for these samples.

## What I expect

Q1: CANNOT TELL or ONE RELATION 0.6, NOT ONE 0.4. Q2: DIFFERENT 0.95 in every sample. Q3: a trend with mass or temperature in HIFLUGCS 0.5. Q4: NO ONE TREND 0.7 (galaxies show hardly any trend of A among themselves), CANNOT TELL 0.25, ONE TREND 0.05.

## Files

`crr1.py known | read | mutate | grade`; outputs `known.out`, `read.out`, `read.json`, `mutate.out`, `grade.out`, `bodies.csv`.

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
