# OSS1, frozen page: can one sound speed make the gas-rich ultra-diffuse galaxies slow and leave the SPARC dwarfs on the law?

Written and committed on 31 December 2026 before the program was run. Information only; it adopts nothing and moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. Cold dark energy, never a particle.

## The question

A proposal put forward on 31 December (a cold fluid steered by a time field, with a sound speed c_s) says the law's extra pull is cut, where the fluid cannot gather, by the factor

    f = 1 / (1 + lambda_J^2 / R^2),   lambda_J = c_s / sqrt(G rho_b),

with rho_b the density of ordinary matter, and that one c_s of 10 to 15 km/s makes the gas-rich ultra-diffuse galaxies feel just under half the law's pull. The proposal fixes neither which density nor which radius; this page fixes them.

## What is computed

- **Density and radius:** R is the outermost radius measured (SPARC: the last point of the curve; ultra-diffuse galaxies: R_kpc of RAW10's table for sample A, 3 Re for Zhou et al.'s sample B, as HBM1 uses them). rho_b is the mean density of ordinary matter inside R, 3 M_b / (4 pi R^3). Then lambda_J^2 / R^2 = (4 pi / 3) c_s^2 / V_N^2, with V_N^2 = G M_b / R.
- **SPARC:** M_b(<R) = R V_bar^2 / G at the last point, with V_bar^2 = V_gas|V_gas| + 0.5 V_disk|V_disk| + 0.7 V_bul|V_bul| (G = 4.30091e-6 kpc (km/s)^2 / Msun). The law: g_law = g_N nu(g_N / a0), nu(y) = 1/2 + sqrt(1/4 + 1/y), a0 = 1.2e-10 m/s^2 (canonical row; a0 = 0.94e-10 shown, no vote). Observed g_obs = V_obs^2 / R. Model: g_mod = g_N + f (g_law - g_N).
- **The dwarf bin:** SPARC galaxies (quality 1 or 2, inclination 30 degrees or more) whose V_N at the last point lies between the 10th and 90th percentile of V_N of the ultra-diffuse galaxies (samples A and B together).
- **Ultra-diffuse galaxies:** the model's offset, median over A and B together of log10(g_mod / g_law) at R.
- **Scan:** c_s from 0 to 40 km/s in steps of 0.5.

## Lines

For each c_s:
- **UDG ok:** the median model offset of the ultra-diffuse galaxies lies inside HBM1's joint 95 per cent interval, [-0.53, -0.22] dex.
- **SPARC ok:** in the dwarf bin, the median of log10(g_obs / g_mod) lies within 0.10 dex of zero.

Word:
- **ONE SOUND SPEED DOES BOTH:** at least one c_s is UDG ok and SPARC ok.
- **NO SOUND SPEED DOES BOTH:** no c_s is both, and the dwarf bin holds 10 galaxies or more.
- **CANNOT TELL:** fewer than 10 galaxies in the dwarf bin.

## Known answers, checked first; if one fails the word is NOT EVALUABLE

1. At c_s = 0 the model is the law: every offset is 0 to 1e-12.
2. nu(1) = 1.6180 to 4 places.
3. DDO 154, last point (5.92 kpc, gas 15.64, disk 6.26 km/s): V_bar = sqrt(15.64^2 + 0.5 x 6.26^2) = 16.25 km/s; the program agrees to 0.01 km/s.

## Mutation, written to a separate output

The ultra-diffuse galaxies' V_N multiplied by 3 (made as deep as bright SPARC discs): the dwarf bin moves away, and some c_s must then be both. If none is, the lines cannot pass and the word is NOT EVALUABLE.

## Rows that carry no vote

a0 = 0.94e-10; rho_b taken as the density at R of a thin shell (factor 4 pi in place of 4 pi / 3); SPARC quality 1 only.

## What this page cannot say

It is not blind: the factor depends on V_N alone, so the answer can be guessed from the formula. It fixes a choice of density and radius the proposal left open; another choice is another test. It says nothing about form B or about the rest of the proposal.
