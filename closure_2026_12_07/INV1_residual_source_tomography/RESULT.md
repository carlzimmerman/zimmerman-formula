# INV1 RESULT: (c) NEITHER on both footings. The residual has no common phase-space ceiling, and it is not proportional to the gas across ellipticals and clusters. Inside X-COP alone it is close to proportional: K = 2.5 / 2.2 with 0.10 / 0.12 dex scatter (information)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B, rule 6 and P9 stay ADOPTED. This is a data diagnostic, not an
action, and it adopts nothing. NOT BLIND: the record's numbers on these inputs were known (QX18, EIM1, QX20, RB1).
Criteria: `INV1_CRITERIA.md`, committed and pushed alone before any number (origin f5e510baac). One main run, with no
departure. Script `inv1.py` produces `inv1.out` / `inv1.json`; the twin `inv1.py --mutate` produces `inv1_MUTATE.*` and
BITES. Lean: `INV1.lean` exit 0; `INV1_MUTATE.lean` exit 1 (planted "gas-proportional" and "ceiling", both refused).
No particle is adopted. The fermion masses below are information only.

## The idea, graded

The idea is Neon's: run rule 6 backwards. Take the law with no cold component, and in each radial shell compute the
residual a system needs, Delta_rho = rho_tot - rho_b - rho_phantom. Then ask two questions. Does that residual have a
common phase-space ceiling? Is it proportional to the gas?

The hot sample is 19 systems. Seven are X-ray ellipticals: QX18's Humphrey+2006 masses, Kroupa stars, and EIM1's B18
gas. Twelve are X-COP clusters, built the way RB1 builds them: M_FORW, MGAS, and MSTAR, with stars imputed for five.
SPARC is the control.

## Controls (all PASS)

| control | canonical | alt | line |
|---|---|---|---|
| K1 SPARC median (M_obs - M_law)/M_obs, 2696 points | +0.059 | -0.006 | abs. value <= 0.10 |
| K2 the same, Newton twin | +0.631 | +0.631 | >= 0.25 |
| K3 E model reproduces QX18's D | 1.2e-5 | 3.7e-5 | <= 1e-3 |
| K4 copied Bullet code reproduces RB1's law-only M300 | 0 | (not run) | <= 0.5 % |
| K5 shell bookkeeping | 2e-16 | 0 | <= 1e-9 |

On discs the law with no cold component leaves no residual: 6 % and -0.6 %, against 63 % for Newton.

## Reading (a): common phase-space ceiling. NO COMMON CEILING on both footings

| | canonical | alt | line |
|---|---|---|---|
| a1: sd of log Q_max over 19 systems | 1.277 | 1.256 | <= 0.30 |
| a2: class gap, mean log Q_max E minus X | 2.501 (-0.22 vs -2.72) | 2.435 | <= 0.30 |
| a3: share of systems whose Q_max is not at the inner edge | 2 / 19 | 2 / 19 | >= 2/3 |

Q_max is in Msun kpc^-3 (km/s)^-3. All three parts fail.

- The ellipticals' residual phase-space density is about 300 times the clusters' (2.5 dex), the size estimated by hand.
- In 17 of 19 systems the maximum sits at the innermost shell the data reach. So a "ceiling" read from these data would
  be the inner edge of the data, not a property of the residual.
- Information only, no particle adopted. The Pauli bound (g = 2) at the class-mean Q_max gives about 14 eV for the
  ellipticals and 3.3 eV for X-COP; the Tremaine-Gunn thermal bound gives 16 / 3.9 eV (canonical; alt 13 / 3.3 eV).
  Neither is a measurement of a mass. Both are lower bounds set by the innermost shell.

## Reading (b): gas proportionality. NOT GAS-PROPORTIONAL on both footings

K = Delta_M(<r_ap) / M_gas(<r_ap), where r_ap is 8 Re for the ellipticals and R500 for X-COP (all 12 reach it).

| | canonical | alt | line |
|---|---|---|---|
| b1: share with a positive residual | 19 / 19 | 18 / 19 (NGC 4125 -0.23) | >= 0.90 |
| b2: sd of log K | 0.454 | 0.450 | <= 0.25 |
| b3: class gap in mean log K, E vs X | 0.338 (+0.76 vs +0.42) | 0.493 | <= 0.25 |

b1 passes, but b2 and b3 fail. Among the ellipticals K runs from 0.5 to 39 on canonical. NGC 4649 is at 39, NGC 4472 at
16, NGC 720 at 14 and NGC 1407 at 15; NGC 4125 is at 0.46, NGC 6482 at 0.97 and NGC 4261 at 3.2. These are the same four
heavy and three near-zero galaxies QX18 found. The residual tracks neither the gas nor the stars in this class.

Brackets, reported and not graded, all read the same two words on both footings: Salpeter stars, the stellar central
sigma, the inverse-law source M_src in place of Delta_M, and the 7 X-COP clusters with measured stars.

**Information: inside X-COP alone the residual is close to gas-proportional.**
- K = 2.52 (canonical) and 2.17 (alt), with scatter 0.104 / 0.116 dex over 12 clusters, under the 0.25 line.
- That is the Combes-like statement, and it holds on these 12 clusters. The criteria grade the hot sample as a whole,
  and the ellipticals break it.
- In X-COP the residual is 0.62 / 0.49 of the law's own mass at R500. Combes (arXiv:2611.08702, HIFLUGCS) reports
  M_dark / M_MOND of 0.53 with the simple function and 0.41 with the RAR function. Our numbers sit in the same place.
- In the innermost shell (0.1-0.2 R500), Delta_rho / rho_gas = 7.5 / 7.2. Famaey et al. (arXiv:2410.02612, CLASH) report
  a ratio of order 10 inside about 400 kpc.
- In every cluster the ratio is lower in the last shell than in the first. In 7 of 12 it is at most 0.3 in the last
  shell (0.75-1 R500), and in A644 it reaches -5.2. So the proportionality holds for the enclosed mass at R500, not shell
  by shell.
- The Bullet in its 300 kpc cylinders (projected, not graded): K300 = 6.2 / 7.5 (main / sub) on canonical and 6.0 / 7.2
  on alt. That is the inner-shell size, not the R500 size.

## Word

**(c) NEITHER, on canonical and on alt.** It was expected by hand before any number. The residual the law leaves in
hot systems has no common phase-space ceiling, and it is not one multiple of the gas across ellipticals and clusters.

Within the clusters alone, the enclosed residual is about 2.2-2.5 times the gas at R500, with 0.1 dex scatter. Shell by
shell it is not proportional, and in the ellipticals it is not proportional at all.

For rule 6 this means the following:
- Data run backwards do not hand rule 6 a fermion-like ceiling.
- They do hand it a cluster-only gas multiple. It is comparable to the record's cold accounting, but it was not graded
  against it here.

## GRN1 (information; one control)

Hernandez (arXiv:2604.10811 v3, now titled "A detailed MOND modelling of the Bullet Cluster", accepted in ApJL), checked
against the paper:
- Section IV gives the QUMOND total as 9.985e14 Msun. Table 1 prints 9.989e14.
- R26's kappa map gives 12.922e14 Msun over a 1500 x 1100 kpc region.
- So the model accounts for 77.3 % of the lensing mass. The residual is 2.933e14 (2.937e14 elsewhere in the paper).
- His nu is the record's law exactly. He uses a0 = 1.2e-10, a grid 50 Mpc deep and no external field. His M_p is 7.240e14
  on 2.748e14 of baryons.

The Gauss check was run on RB1's own Bullet model, law only. The galaxies were taken two ways: RB1's two smooth Plummers,
and 219 Plummer clumps of a = 2 kpc drawn from the same Plummers.

Consistency check: the smooth BCG1 cylinder, baryons plus phantom, gives 4.2032e13 + 6.9183e13 = 1.1122e14. That is RB1's
M300.

| a0 | 300 kpc BCG1 / BCG3 phantom, grainy gain | Hernandez box +-25 Mpc, gain | share from abs(z) > 2 Mpc | 10 Mpc sphere, gain (K7) |
|---|---|---|---|---|
| canonical | 6.92e13 / 4.98e13: -0.13 % / +0.64 % | 3.00e14: -0.09 % | 0.146 | +0.008 %: PASS |
| alt | 7.75e13 / 5.55e13: -0.13 % / +0.66 % | 3.34e14: -0.09 % | 0.141 | +0.008 %: PASS |
| 1.2e-10 (Hernandez's) | 8.02e13 / 5.74e13: -0.12 % / +0.67 % | 3.46e14: -0.09 % | 0.140 | +0.008 %: PASS |

- **Gauss holds (K7 PASS).** At 10 Mpc the monopole is fixed, and the grainy and smooth phantoms agree to 1e-4.
- **Point-like galaxies redistribute almost nothing.** On this model, making the galaxies grainy moves the phantom by
  under 0.7 % in each 300 kpc cylinder and by 0.09 % in Hernandez's box. So graininess itself cannot give a 30 % gain
  here.
- **The deep column is a domain effect of 14 %.** The box's 50 Mpc depth contributes 14 % of its phantom from beyond
  2 Mpc of the plane. That share is real, but it is a property of the aperture, not of the galaxies.
- **The size of Hernandez's phantom is not reproduced.** Our box phantom at his a0 is 3.46e14. Scaled to his baryon mass
  by sqrt(2.748e14 / 1.46e14), it is 4.74e14 against his 7.24e14 (ratio 0.66; canonical 0.57, alt 0.63).
- On this model his larger phantom must therefore come from his baryon layout: a beta = 1 gas with r_X = 627 kpc,
  2.545e14 of gas, and galaxies placed as R26's 219 members. It does not come from point-like galaxies or from the box.
  This is information, not a refutation: the two baryon models differ, and the scaling is a deep-MOND estimate.
- For comparison, Famaey (arXiv:2605.10022) reads the residual within 300 kpc as needing about 7.5-8 times the baryons,
  where the law gives 2.8 / 3.3. RB1's model gives (baryons + phantom) / baryons of 2.65 / 3.11 at BCG1 / BCG3 on
  canonical.

## Not verified, and limits

- X-COP has no temperature profile on disk, so sigma is the isothermal estimate from the total mass. The ellipticals'
  stellar-sigma bracket changes no word.
- The elliptical masses are Humphrey's NFW+stars fits, not raw profiles. Gas reaching 8 Re is not stated per galaxy (EIM1).
- Five X-COP stellar profiles are imputed (RB1's median f*). The 7-cluster bracket reads the same words.
- Combes' M_MOND is read as the law's own dynamical mass; her paper's exact definition was seen only in a summary.
