# OFC1 frozen criteria: can a standing clock be the cold halo of a galaxy cluster, at any stiffness, or with any function of its rate?

2026-12-22. Committed alone, before any program of this lane existed and before any mass, gas or star value of these clusters was read for it. A search helper had opened the X-COP files to read their headers and radii. Part A3 of `../CLR1_closing_rule/FROZEN_CRITERIA.md`.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11 m/s^2) and alt (1.1312e-10) graded apart, never pooled. Cold dark energy, never a particle. No download.

## 1. What is on the record, and what is not

- CLS1 (`closure_2026_11_10/CLS1_cluster_state_in_action`): with form B's quadratic clock and the law on, no standing cluster at mu_K >= 198; necessary conditions leave 2.97 to 4.43 per Mpc (alt 2.88 to 4.23), where a **scan** built 0 of 7. "A scan, not a proof."
- KQ1 (`closure_2026_11_07`): cannot form the core. MK1: 0 of 701 values fit clusters. CLS2: the pooled mass wants 3.22. QX12 iteration 1: any barotrope, galaxies against clusters with a common zero of the potential: ALIVE.
- That window overlaps the one OPR5 A1 leaves for galaxies (2.28 to 3.52 / 2.58 to 3.35). **So one soft clock for everything is not shut by the record.** That is why this lane matters.
- Not on the record: a test without a scan; clusters against clusters for any function of the rate.

**Not blind.** By hand, for a made-up cluster of 1e15 Msun and concentration 4: without the law's extra pull the core holds 9 times too much; with it, statistic D below is about ln 3.4. The first number led to the expectation "A3 SHUT 0.85" in CLR1_closing_rule; it left the law out and was too sure.

## 2. The two identities

g is the measured pull. With the law on, the cold mass is M_c(r) = r^2 g^2/(G (a0 + g)) - M_gas - M_stars.

- **P1, quadratic clock.** Standing: rho_c = mu^2 psi/(4 pi G), psi(s) = pull summed from s to the halo's edge R. So G M_c(r) = mu^2 I(r;R), I = integral of psi s^2 ds from 0 to r. **M_c/I must be the same at every radius, whatever mu.** D = ln[M_c(100 kpc)/I(100 kpc;R)] - ln[M_c(R)/I(R;R)]. Zero if a standing clock is the halo; positive if the core is too heavy. R is free for every cluster, 0.3 Mpc to R200, and the kindest R (smallest D, not below 0) counts.
- **P2, any function of the rate.** Standing: g/|d ln rho_c/dr| depends on rho_c alone, one function for all clusters. At a fixed cold density its slope beta with cluster mass must be 0. Halos of equal density and growing depth give about 2/3.

## 3. Data

- **X-COP, votes:** 12 clusters, `real_research/data/xcop/<NAME>/`: `_hydro_mass.fits` (RADIUS kpc, M_FORW, EM_FORW), `_fgas_profile.fits` (RADIUS in units of R500, MGAS), `_mstar.fits` (7 clusters, HDU2 in kpc), `xcop_r500_ettori2019.json` (R500, R200 in Mpc). For the 5 without stars: the largest of the seven at the same radius, the kindest choice. Inside 30 kpc the pull is held at its 30 kpc value.
- **CLASH, lensing, must not disagree:** `real_research/data/clash_rar_tian2020_fig2.tsv` (20 clusters, 14 to 600 kpc). P1 with r = 100 kpc against the largest radius given, R from there to 2 Mpc with the pull continued as 1/r. The 4 mergers (MACS0416, 0647, 0717, 1149) out, and in as a row. P2 only if at least 12 give a slope of the cold density.
- **Errors:** 1,000 draws of the listed errors; stars 30 per cent; and **a common 0.2 in D** for hydrostatic mass in the core, which does not shrink with the number of clusters.

## 4. Words, per footing

- **P1:** SHUT if mean D is at least 5 of its errors (common 0.2 included) and at least 9 of 12 clusters have D above 2 of their own. WINDOW if mean D is below 3 errors. Else CANNOT TELL.
- **P2:** at rho_c = 1e15 Msun/Mpc^3. SHUT if beta is at least 5 errors from 0, the error taken from 1,000 made-up samples in which one function is true and the real errors are applied. WINDOW below 3. Else CANNOT TELL.
- **Lane word (A3):** SHUT if both are SHUT. WINDOW if P1 reads WINDOW. Else CANNOT TELL; if P1 alone is SHUT this is said beside it: the clock as written cannot stand in clusters, another function of its rate is not excluded.
- **FRAGILE** if a row changes the word: core radius 50, 150, 200 kpc; stars twice as heavy; core mass 20 per cent lower; without A2319; the 7 with measured stars only; NFW column in place of M_FORW; R up to 1.5 R200; common error 0.3; P2 at 5e14 and 2e15; CLASH with D below 3 errors.

Reported, no word: every cluster's own mu from M_c(R)/I(R;R) beside the galaxies' window; both parts without the law's extra pull; how fast the core would grow if the clock fell instead of standing.

## 5. Checks before a real word

(a) A planted standing halo (mu 3.2, ordinary matter like the real gas and stars, law on) through the same program: D within 0.02 of 0. (b) A planted NFW cluster of 1e15 and c 4: D positive. (c) Twelve planted clusters sharing one function of another shape: beta within 2 errors of 0. (d) Sabotage: real clusters with the cold mass replaced by the standing solution must read WINDOW, separate output, exit 1.
A second program, written from this page alone by an agent that sees no result of the first: same words, else the milder one. Then a hostile reader with everything.

## 6. What it would mean

SHUT: form B's equation cannot make the halos of clusters with any clock whose pressure follows its rate. Rule 5 already puts those halos in by hand; this would say that it must. WINDOW: one soft clock near 3 per Mpc stays possible for everything, and that is the lead to follow. Not covered by either word: a clock whose pressure also depends on the pull, and halos made of crossing streams.

Expected, written now: P1 SHUT 0.55, CANNOT TELL 0.3. P2 SHUT 0.35, CANNOT TELL 0.4. Lane word SHUT 0.3, CANNOT TELL 0.55, WINDOW 0.15. FRAGILE 0.6.

Termination line: OFC1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
